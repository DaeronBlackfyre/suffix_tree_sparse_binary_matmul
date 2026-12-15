#include "libsais.hpp"
#include <chrono>
#include <iostream>
// #include <chrono>
// #include <iostream>

namespace libsais_multiplication {

struct RowInfo{
    std::int32_t start, length;
};

void append_rows(const SparseBinaryMatrix& rows, std::vector<int>& text, std::vector<RowInfo>& row_info, std::int32_t first_terminator, std::int32_t sequence_count){
    // unlike the version in suffix array, all terminators are immediately positive (also TODO: text is not resized)
    for (size_t row_index = 0; row_index < rows.size(); ++row_index)
    {
        const auto& row = rows[row_index];

        if (row.size() > static_cast<std::int32_t>(std::numeric_limits<std::int32_t>::max())) {
            throw std::length_error("Sequence is too long.");
        }

        const std::int32_t start = static_cast<std::int32_t>(text.size());

        for (const std::int32_t value : row) {
            text.push_back(static_cast<std::int32_t>(sequence_count + value));
        }

        row_info.push_back({start,static_cast<std::int32_t>(row.size())});

        // unique termiantor for each row/col
        text.push_back(static_cast<std::int32_t>(first_terminator + row_index));
    }
}

// TODO: this was copied from suffix_array, should put it somewhere for both of them
struct RMQ {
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

struct Index {
    std::vector<std::int32_t> text;
    std::vector<std::int32_t> suffix_array;
    std::vector<std::int32_t> inverse_rank;
    std::vector<std::int32_t> lcp;

    std::vector<RowInfo> row_info_A;
    std::vector<RowInfo> row_info_B;

    RMQ rmq_table;
};

static Index build_index(const LoadedBinarySparseBinaryMatrix& matrix_A, const LoadedBinarySparseBinaryMatrix& matrix_B_transposed, std::int32_t thread_count){
    if (thread_count < 1) {
        throw std::invalid_argument("thread count must be positzive");
    }

    const std::int32_t sequence_count = matrix_A.row_count + matrix_B_transposed.row_count;
    const std::int32_t alphabet_size = sequence_count + matrix_A.column_count;

    Index index;

    index.row_info_A.reserve(matrix_A.row_count);
    index.row_info_B.reserve(matrix_B_transposed.row_count);

    append_rows(matrix_A.rows, index.text, index.row_info_A, 0, sequence_count);
    append_rows(matrix_B_transposed.rows, index.text, index.row_info_B, matrix_A.row_count, sequence_count);

    const std::int32_t text_length = index.text.size();

    index.suffix_array.resize(index.text.size());

    const std::int32_t result = libsais_int_omp(
        index.text.data(),
        index.suffix_array.data(),
        text_length,
        static_cast<std::int32_t>(alphabet_size),
        0,
        thread_count);

    if (result != 0) {
        throw std::runtime_error("libsais suffix array construction failed");
    }

    index.inverse_rank.resize(index.text.size());

    #pragma omp parallel for schedule(static)
    for (std::int32_t rank = 0; rank < text_length; ++rank) {
        index.inverse_rank[static_cast<std::int32_t>(index.suffix_array[rank])] = rank;
    }

    std::vector<std::int32_t> plcp(index.text.size());
    index.lcp.resize(index.text.size());

    const std::int32_t plcp_result = libsais_plcp_int_omp(
        index.text.data(),
        index.suffix_array.data(),
        plcp.data(),
        text_length,
        thread_count);

    if (plcp_result != 0) {
        throw std::runtime_error("libsais PLCP construction failed.");
    }

    const std::int32_t lcp_result = libsais_lcp_omp(
        plcp.data(),
        index.suffix_array.data(),
        index.lcp.data(),
        text_length,
        thread_count);

    if (lcp_result != 0) {
        throw std::runtime_error("libsais LCP construction failed.");
    }

    index.rmq_table = build_sparse_table(std::move(index.lcp));

    return index;
}


// query related (copied from suffix array)
std::int32_t range_min(const RMQ& rmq, size_t l, size_t r){
    assert(l <= r && r < rmq.table[0].size());

    size_t interval_length = r - l + 1;
    std::int32_t level = static_cast<std::int32_t>(std::bit_width(interval_length) - 1);
    std::int32_t block_length = std::int32_t{1} << level;

    std::int32_t left_minimum = rmq.table[level][l];

    std::int32_t right_start = r - block_length + 1;
    std::int32_t right_minimum = rmq.table[level][right_start];

    return std::min(left_minimum, right_minimum);
}

std::int32_t lcp_between_pos(const Index& index, std::int32_t position_A, std::int32_t position_B){
    std::int32_t n = index.text.size();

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
        index.rmq_table,
        lower_rank + 1,
        upper_rank
    );
}

}

using namespace libsais_multiplication;

SparseResultMatrix multiply_libsais(const LoadedBinarySparseBinaryMatrix& a, const LoadedBinarySparseBinaryMatrix& b_t, const std::int32_t thread_count){
    // auto start = std::chrono::high_resolution_clock::now();
    Index index = build_index(a, b_t, thread_count);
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
    // std::cout << "Libsais build: " << duration_cast<std::chrono::milliseconds>(middle - start).count() << "ms" << std::endl;
    // std::cout << "Libsais query: " << duration_cast<std::chrono::milliseconds>(stop - middle).count() << "ms" << std::endl;
    
    return res;
}
