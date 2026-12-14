#include "libsais.hpp"

namespace libsais_multiplication {

struct RowInfo{
    std::int32_t start, length;
};

void append_rows(const SparseBinaryMatrix& rows, std::vector<int>& text, std::vector<RowInfo>& row_info, size_t first_terminator, size_t sequence_count){
    // unlike the version in suffix array, all terminators are immediately positive (also TODO: text is not resized)
    for (size_t row_index = 0; row_index < rows.size(); ++row_index)
    {
        const auto& row = rows[row_index];

        if (row.size() > static_cast<size_t>(std::numeric_limits<std::int32_t>::max())) {
            throw std::length_error("Sequence is too long.");
        }

        const std::int32_t start = static_cast<std::int32_t>(text.size());

        for (const size_t value : row) {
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
    std::vector<std::size_t> floor_log;
};

RMQ build_sparse_table(const std::vector<std::int32_t>&& lcp){
    size_t n = lcp.size();

    if (n == 0){
        return {};
    }

    std::vector<size_t> floor_log(n+1, 0);

    for (size_t i = 2; i < n+1; ++i){
        floor_log[i] = floor_log[i / 2] + 1;
    }

    const size_t level_count = floor_log[n] + 1;

    std::vector<std::vector<std::int32_t>> table(level_count);

    table[0] = std::move(lcp);

    for(size_t level = 1; level < level_count; ++level){
        size_t interval_length = std::size_t{1} << level; // 2 ^ level
        size_t half_length = interval_length / 2;

        size_t valid_starts = n - interval_length + 1;
        table[level].resize(valid_starts);

        for(size_t i = 0; i < valid_starts; ++i){
            size_t left_minimum = table[level - 1][i];
            size_t right_minimum = table[level - 1][i + half_length];

            table[level][i] = std::min(left_minimum, right_minimum);
        }
    }

    return {std::move(table), std::move(floor_log)};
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

    const size_t sequence_count = matrix_A.row_count + matrix_B_transposed.row_count;
    const size_t alphabet_size = sequence_count + matrix_A.column_count;

    Index index;

    index.row_info_A.reserve(matrix_A.row_count);
    index.row_info_B.reserve(matrix_B_transposed.row_count);

    append_rows(matrix_A.rows, index.text, index.row_info_A, 0, sequence_count);
    append_rows(matrix_B_transposed.rows, index.text, index.row_info_B, matrix_A.row_count, sequence_count);

    const size_t text_length = index.text.size();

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

    #pragma omp parallel for schedule(static) num_threads(thread_count)
    for (size_t rank = 0; rank < text_length; ++rank) {
        index.inverse_rank[static_cast<size_t>(index.suffix_array[rank])] = rank;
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

    index.rmq_table = build_sparse_table(std::move(index.lcp), thread_count);

        return index;
    }


// query related (copied from suffix array)
size_t range_min(const RMQ& rmq, size_t l, size_t r){
    assert(l <= r && r < rmq.table[0].size());

    size_t interval_length = r - l + 1;
    size_t level = rmq.floor_log[interval_length];
    size_t block_length = size_t{1} << level;

    size_t left_minimum = rmq.table[level][l];

    size_t right_start = r - block_length + 1;
    size_t right_minimum = rmq.table[level][right_start];

    return std::min(left_minimum, right_minimum);
}

size_t lcp_between_pos(const MatrixSuffixIndex& index, size_t position_A, size_t position_B){
    size_t n = index.text.size();

    assert(position_A < n);
    assert(position_B < n);

    if (position_A == position_B){
        return n - position_A;
    }

    size_t rank_A = index.inverse_rank[position_A];
    size_t rank_B = index.inverse_rank[position_B];

    if(rank_A > rank_B){
        std::swap(rank_A, rank_B);
    }

    return range_min(
        index.rmq_table,
        rank_A + 1,
        rank_B
    );
}

size_t query_lcp(const Index& index, size_t row_A, size_t offset_A, size_t row_B, size_t offset_B){

    RowInfo info_A = index.row_info_A[row_A];
    RowInfo info_B = index.row_info_B[row_B];

    size_t remaining_A = info_A.length - offset_A;
    size_t remaining_B = info_B.length - offset_B;

    if(remaining_A == 0 || remaining_B == 0){
        return 0;
    }

    size_t position_A = info_A.start + offset_A;
    size_t position_B = info_B.start + offset_B;

    size_t raw_lcp = lcp_between_pos(
        index,
        position_A,
        position_B
    );

    return std::min({raw_lcp, remaining_A, remaining_B});
}

}

using namespace libsais_multiplication;

SparseResultMatrix multiply_libsais(const LoadedBinarySparseBinaryMatrix& a, const LoadedBinarySparseBinaryMatrix& b_t, const int thread_count){
    MatrixSuffixIndex index = MatrixSuffixIndex::build(a, b_t, thread_count);

    SparseResultMatrix res(a.row_count, b_t.row_count, std::vector<SparseResultRow>(a.row_count));

    #pragma omp parallel for schedule(dynamic) num_threads(thread_count) // TODO: test other scheduling
    for(size_t i = 0; i < a.row_count; ++i){
        for(size_t j = 0; j < b_t.row_count; ++j){
            size_t sum = 0;
            size_t a_it = 0, b_it = 0;
            const SparseRow& a_row = a.rows[i];
            const SparseRow& b_col = b_t.rows[j];

            while(a_it < a_row.size() && b_it < b_col.size()){
                size_t t = query_lcp(index, i, a_it, j, b_it);
                if(t == 0){
                    // prefixes dont match -> advance "smaller" string
                    if(a_row[a_it] < b_col[b_it]){
                        ++a_it;
                    }
                    else {
                        ++b_it;
                    }
                }
                else {
                    // found a prefix match, advance both by the length
                    sum += t;
                    a_it += t;
                    b_it += t;
                }
            }
            if(sum != 0)
                res.rows[i].push_back(SparseEntry(j,sum));
        }
    }
    
    return res;
}
