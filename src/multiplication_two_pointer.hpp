#pragma once
#include "matrix_types.hpp"

// size_t intersection_two_pointer(const SparseRow& a, const SparseRow& b);
DenseMatrix multiply_two_pointer(const SparseBinaryMatrix& a, const SparseBinaryMatrix& b_t);
SparseResultMatrix multiply_two_pointer(const LoadedBinarySparseBinaryMatrix& a, const LoadedBinarySparseBinaryMatrix& b_t);
SparseResultMatrix multiply_two_pointer_parallel(const LoadedBinarySparseBinaryMatrix& a, const LoadedBinarySparseBinaryMatrix& b_t);
