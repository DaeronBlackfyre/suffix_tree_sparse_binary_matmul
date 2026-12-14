#pragma once
#include <cstdint>
#include <vector>

using DenseMatrix = std::vector<std::vector<int>>;
using DenseBinaryMatrix = std::vector<std::vector<bool>>;

using SparseRow = std::vector<size_t>;
using SparseBinaryMatrix = std::vector<SparseRow>;

struct LoadedBinarySparseBinaryMatrix {
    std::size_t row_count = 0;
    std::size_t column_count = 0;
    SparseBinaryMatrix rows;
};

struct SparseEntry{
    size_t column_index;
    int value;
};

using SparseResultRow = std::vector<SparseEntry>;

struct SparseResultMatrix {
    std::size_t row_count;
    std::size_t column_count;
    std::vector<SparseResultRow> rows;
};
