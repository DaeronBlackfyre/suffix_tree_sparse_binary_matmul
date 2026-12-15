#include "multiplication_suffix_array_parallel.hpp"
#include "matrix_types.hpp"
#include <atomic>
#include <cstddef>
#include <vector>
// Kasai's algorithm

namespace suffix_array_parallel {


struct RowInfo{
    std::int32_t start, length;
};

std::int32_t append_rows(const SparseBinaryMatrix& rows, std::vector<int>& text, std::vector<RowInfo>& row_info, std::int32_t global_row_index){
    // TODO: combine with the compression directly, no need to use signed when I know the amount of terminals

    std::vector<std::int32_t> offsets(rows.size()+1, text.size());

    for(size_t i = 0; i < rows.size(); ++i){
        offsets[i+1] = offsets[i] + rows[i].size() + 1;
    }

    text.resize(offsets[rows.size()], 0);
    row_info.resize(rows.size());

    #pragma omp parallel for schedule(dynamic)
    for (size_t i = 0; i < rows.size(); ++i) {
        std::int32_t pos = offsets[i];

        RowInfo info;
        info.start = pos;
        info.length = rows[i].size();

        for (size_t j = 0; j < rows[i].size(); ++j) {
            text[pos++] = rows[i][j];
        }

        int terminal = -static_cast<int>(global_row_index+i);
        text[pos] = terminal;

        row_info[i] = info;
    }
    return global_row_index + rows.size();
}

std::vector<std::int32_t> build_cyclic_shift_order(const std::vector<std::int32_t>& symbols){
    std::int32_t n = symbols.size();

    // The final symbol must be the unique smallest symbol.
    // Here that symbol is 0.

    if(n == 1){
        return {0};
    }

    std::int32_t maximum_symbol = *std::max_element(symbols.begin(), symbols.end());// TODO: store max when doing the compression and pass it instead

    std::vector<std::atomic<std::int32_t>> count(maximum_symbol + 1);

    #pragma omp parallel for schedule(dynamic)
    for(auto& c : count){
        c = 0;
    }

    #pragma omp parallel for schedule(dynamic)
    for(const auto& symbol : symbols){
        count[symbol]++;
    }
    
    // performance difference to the following negligible

    // std::vector<std::vector<std::int32_t>> local_counts(
    //     omp_get_max_threads(),
    //     std::vector<std::int32_t>(maximum_symbol+1, 0)
    // );

    // #pragma omp parallel for schedule(static)
    // for(const auto& s : symbols) {
    //     local_counts[omp_get_thread_num()][s]++;
    // }

    // std::vector<std::int32_t> count(maximum_symbol + 1, 0);
    // #pragma omp parallel for schedule(static)
    // for (std::int32_t symbol = 0; symbol < count.size(); ++symbol) {
    //     std::int32_t sum = 0;

    //     for (const auto& local_count : local_counts) {
    //         sum += local_count[static_cast<std::int32_t>(symbol)];
    //     }

    //     count[static_cast<std::int32_t>(symbol)] = sum;
    // }

    // accumulate counts
    for(std::int32_t symbol = 1; symbol <= maximum_symbol; ++symbol){ //since symbols is compressed, this should iterate over all possible symbols
        count[symbol] += count[symbol - 1];
    }

    std::vector<std::int32_t> order(n); // text positions, sorted by the symbol at each position.

    for (int i = n-1; i >= 0; --i) {
        int symbol = symbols[i];
        count[symbol]--; // needed to avoid two entries with the same count getting mapped to the same value, count no longer accumulated count after this
        order[count[symbol]] = i;
    }

    // Assign the initial equivalence classes.
    std::vector<std::int32_t> classes(n);
    std::int32_t class_count = 0;

    classes[order[0]] = class_count; // order[0] should be n-1

    for(std::int32_t i = 1; i < n; ++i){
        std::int32_t current_pos = order[i];
        std::int32_t prev_pos = order[i-1];

        if(symbols[current_pos] != symbols[prev_pos]){
            ++class_count;
        }

        classes[current_pos] = class_count - 1;
    }

    ++class_count;

    std::int32_t length = 1;

    while (length < n && class_count < n){
        std::vector<std::int32_t> shifted_order(n);

        #pragma omp parallel for schedule(dynamic)
        for(std::int32_t i = 0; i < n; ++i){
            if (order[i] >= length){
                shifted_order[i] = order[i] - length;
            }
            else{
                shifted_order[i] = order[i] + n - length;
            }
        }

        // Stable counting sort by the first class of each shifted cyclic block.
        std::vector<std::atomic<std::int32_t>> count(class_count);

        #pragma omp parallel for schedule(dynamic)
        for(auto& c : count){
            c = 0;
        }

        #pragma omp parallel for schedule(dynamic)
        for (const auto& position : shifted_order){
            count[classes[position]]++;
        }

        for (std::int32_t class_id = 1; class_id < class_count; ++class_id){
            count[class_id] = count[class_id] + count[class_id - 1];
        }

        for (int i = n - 1; i >= 0; --i){
            std::int32_t position = shifted_order[i];
            std::int32_t class_id = classes[position];

            count[class_id]--;
            order[count[class_id]] = position;
        }

        // Reassign classes using pairs of classes:
        // (first half, second half).
        std::vector<std::int32_t> new_classes(n);
        std::int32_t new_class_count = 1;

        new_classes[order[0]] = 0;

        // TODO: paralleize this?
        for (std::int32_t i = 1; i < n; ++i){
            std::int32_t current_pos = order[i];
            std::int32_t prev_pos = order[i - 1];

            if (classes[current_pos] != classes[prev_pos] || classes[(current_pos + length) % n] != classes[(prev_pos + length) % n]){
                ++new_class_count;
            }

            new_classes[current_pos] = new_class_count - 1;
        }
        std::vector<std::int32_t> class_boundaries(n, 0);

        classes = new_classes;
        class_count = new_class_count;
        length = 2 * length;
    }

    return order;
}

std::vector<std::int32_t> build_suffix_array(const std::vector<int>& text){
    std::int32_t n = text.size();

    if(n == 0){
        return std::vector<std::int32_t>();
    }

    std::vector<int> sorted_symbols = text;// = SORTED UNIQUE COPY of text
    std::sort(sorted_symbols.begin(), sorted_symbols.end());
    sorted_symbols.erase( unique( sorted_symbols.begin(), sorted_symbols.end() ), sorted_symbols.end() );

    std::vector<std::int32_t> encoded_text; // TODO: reserve space here

    for(const auto& t : text){
        std::int32_t compressed_value = std::distance(sorted_symbols.begin(), std::lower_bound(sorted_symbols.begin(), sorted_symbols.end(), t));
        encoded_text.push_back(compressed_value+1);
    }
    encoded_text.push_back(0);

    // The added 0 is a unique global sentinel:
    // it is smaller than every encoded text symbol.

    std::vector<std::int32_t> extended_suffix_array = build_cyclic_shift_order(encoded_text);

    std::vector<std::int32_t> suffix_array;

    for(const auto& pos : extended_suffix_array){
        if(pos != n){
            suffix_array.push_back(pos);
        }
    }

    return suffix_array;
}

struct SuffixArrayData{
    std::vector<std::int32_t> inverse_rank;
    std::vector<std::int32_t> lcp;
};

SuffixArrayData build_lcp(const std::vector<int>& text, const std::vector<std::int32_t>& suffix_array){
    std::int32_t n = text.size();

    std::vector<std::int32_t> inverse_rank(n);
    std::vector<std::int32_t> lcp(n);

    #pragma omp parallel for schedule(static)
    for (std::int32_t rank = 0; rank < n; ++rank){
        std::int32_t pos = suffix_array[rank];
        inverse_rank[pos] = rank;
    }

    std::int32_t matched_length = 0;

    for (std::int32_t pos = 0; pos < n; ++pos){
        std::int32_t rank = inverse_rank[pos];

        if (rank == 0){
            matched_length = 0;
            continue;
        }

        std::int32_t prev_pos = suffix_array[rank - 1];

        while (pos + matched_length < n && prev_pos + matched_length < n && text[pos + matched_length] == text[prev_pos + matched_length]){
            ++matched_length;
        }

        lcp[rank] = matched_length;

        if (matched_length > 0){
            --matched_length;
        }
    }

    return {
        std::move(inverse_rank),
        std::move(lcp)
    };
}

struct RMQ{
    std::vector<std::vector<std::int32_t>> table;
};

RMQ build_sparse_table(std::vector<std::int32_t>&& lcp){
    size_t n = lcp.size();

    if (n == 0){
        return {};
    }

    const std::int32_t level_count = std::bit_width(n);

    std::vector<std::vector<std::int32_t>> table(level_count);

    table[0] = std::move(lcp);

    for(std::int32_t level = 1; level < level_count; ++level){
        std::int32_t interval_length = std::int32_t{1} << level; // 2 ^ level
        std::int32_t half_length = interval_length / 2;

        std::int32_t valid_starts = n - interval_length + 1;
        table[level].resize(valid_starts);

        #pragma omp parallel for schedule(static)
        for(std::int32_t i = 0; i < valid_starts; ++i){
            std::int32_t left_minimum = table[level - 1][i];
            std::int32_t right_minimum = table[level - 1][i + half_length];

            table[level][i] = std::min(left_minimum, right_minimum);
        }
    }

    return {std::move(table)};
}

struct Index{
    size_t text_length;
    std::vector<RowInfo> row_info_A;
    std::vector<RowInfo> row_info_B;
    std::vector<std::int32_t> inverse_rank;
    RMQ rmq;
};

Index build_index(const SparseBinaryMatrix& matrix_A, const SparseBinaryMatrix& matrix_B){
    std::vector<int> text;
    std::vector<RowInfo> row_info_A;
    std::vector<RowInfo> row_info_B;

    std::int32_t global_row_index = 1;

    global_row_index = append_rows(
        matrix_A,
        text,
        row_info_A,
        global_row_index
    );

    global_row_index = append_rows(
        matrix_B,
        text,
        row_info_B,
        global_row_index
    );

    std::vector<std::int32_t> suffix_array = build_suffix_array(text);
    SuffixArrayData suffix_array_data = build_lcp(text, suffix_array);
    RMQ rmq = build_sparse_table(std::move(suffix_array_data.lcp));

    return Index{
        text.size(),
        std::move(row_info_A),
        std::move(row_info_B),
        std::move(suffix_array_data.inverse_rank),
        std::move(rmq)
    };
}


// query related functions:
std::int32_t range_min(const RMQ& rmq, std::int32_t l, std::int32_t r){
    size_t interval_length = r - l + 1;
    std::int32_t level = static_cast<std::int32_t>(std::bit_width(interval_length) - 1);
    std::int32_t block_length = std::int32_t{1} << level;

    std::int32_t left_minimum = rmq.table[level][l];

    std::int32_t right_start = r - block_length + 1;
    std::int32_t right_minimum = rmq.table[level][right_start];

    return std::min(left_minimum, right_minimum);
}

std::int32_t lcp_between_pos(const Index& index, std::int32_t position_A, std::int32_t position_B){
    std::int32_t n = index.text_length;

    assert(position_A < n);
    assert(position_B < n);

    if (position_A == position_B){
        return n - position_A;
    }

    std::int32_t rank_A = index.inverse_rank[position_A];
    std::int32_t rank_B = index.inverse_rank[position_B];

    const std::int32_t lower_rank = std::min(rank_A, rank_B);
    const std::int32_t upper_rank = std::max(rank_A, rank_B);

    return range_min(
        index.rmq,
        lower_rank + 1,
        upper_rank
    );
}

std::int32_t query_lcp(const Index& index, std::int32_t row_A, std::int32_t offset_A, std::int32_t row_B, std::int32_t offset_B){
    const RowInfo& info_A = index.row_info_A[row_A];
    const RowInfo& info_B = index.row_info_B[row_B];

    std::int32_t remaining_A = info_A.length - offset_A;
    std::int32_t remaining_B = info_B.length - offset_B;

    if(remaining_A == 0 || remaining_B == 0){
        return 0;
    }

    std::int32_t position_A = info_A.start + offset_A;
    std::int32_t position_B = info_B.start + offset_B;

    std::int32_t raw_lcp = lcp_between_pos(
        index,
        position_A,
        position_B
    );

    return std::min({raw_lcp, remaining_A, remaining_B});
}

}
using namespace suffix_array_parallel;


// multiplication

SparseResultMatrix multiply_suffix_array_parallel(const LoadedBinarySparseBinaryMatrix& a, const LoadedBinarySparseBinaryMatrix& b_t){
    // auto start = std::chrono::high_resolution_clock::now();
    Index index = build_index(a.rows, b_t.rows);
    // auto middle = std::chrono::high_resolution_clock::now();

    SparseResultMatrix res(a.row_count, b_t.row_count, std::vector<SparseResultRow>(a.row_count));

    #pragma omp parallel for schedule(dynamic) // TODO: test other scheduling
    for(size_t i = 0; i < a.row_count; ++i){
        for(size_t j = 0; j < b_t.row_count; ++j){
            std::int32_t sum = 0;
            size_t a_it = 0, b_it = 0;
            const SparseRow& a_row = a.rows[i];
            const SparseRow& b_col = b_t.rows[j];

            const RowInfo& info_A = index.row_info_A[i];
            const RowInfo& info_B = index.row_info_B[j];

            while (a_it < a_row.size() && b_it < b_col.size()) {
                const std::int32_t value_A = a_row[a_it];
                const std::int32_t value_B = b_col[b_it];

                // prefixes dont match -> advance "smaller" string
                if (value_A < value_B) {
                    ++a_it;
                    continue;
                }

                if (value_A > value_B) {
                    ++b_it;
                    continue;
                }

                // At least the first element matches, check for further matches
                const std::int32_t position_A = static_cast<std::int32_t>(info_A.start) + a_it;
                const std::int32_t position_B = static_cast<std::int32_t>(info_B.start) + b_it;

                const std::int32_t match_length = lcp_between_pos(index, position_A, position_B);

                // advance both by the LCP
                sum += match_length;
                a_it += match_length;
                b_it += match_length;
            }
            if(sum != 0)
                res.rows[i].push_back(SparseEntry(j,sum));
        }
    }
    // auto stop = std::chrono::high_resolution_clock::now();
    // std::cout << "Suffix Array build: " << duration_cast<std::chrono::milliseconds>(middle - start).count() << "ms" << std::endl;
    // std::cout << "Suffix Array query: " << duration_cast<std::chrono::milliseconds>(stop - middle).count() << "ms" << std::endl;
    return res;
}

