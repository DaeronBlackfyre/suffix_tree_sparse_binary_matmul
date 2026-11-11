#pragma once

#include "matrix_types.hpp"

// size_t intersection_exponential(const SparseRow& a, const SparseRow& b);
DenseMatrix multiply_exponential(const SparseBinaryMatrix& a, const SparseBinaryMatrix& b_t);
SparseResultMatrix multiply_exponential(const LoadedBinarySparseBinaryMatrix& a, const LoadedBinarySparseBinaryMatrix& b_t);
SparseResultMatrix multiply_exponential_parallel(const LoadedBinarySparseBinaryMatrix& a, const LoadedBinarySparseBinaryMatrix& b_t);
