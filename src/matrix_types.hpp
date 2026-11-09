#pragma once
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
