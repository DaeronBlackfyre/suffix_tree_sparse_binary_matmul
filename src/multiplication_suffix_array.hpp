#pragma once

#include "matrix_types.hpp"
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <iterator>
#include <vector>

DenseMatrix multiply_suffix_array(const SparseBinaryMatrix& a, const SparseBinaryMatrix& b_t);
SparseResultMatrix multiply_suffix_array(const LoadedBinarySparseBinaryMatrix& a, const LoadedBinarySparseBinaryMatrix& b_t);
