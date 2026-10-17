#pragma once

#include "matrix_types.hpp"

// size_t intersection_exponential(const SparseRow& a, const SparseRow& b);
DenseMatrix multiply_exponential(const SparseBinaryMatrix& a, const SparseBinaryMatrix& b_t);
