#include "matrix_types.hpp"
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

#include <libsais.h>

SparseResultMatrix multiply_libsais(const LoadedBinarySparseBinaryMatrix& a, const LoadedBinarySparseBinaryMatrix& b_t, const int thread_count = 1);
