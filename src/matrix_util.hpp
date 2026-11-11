#pragma once
#include "matrix_types.hpp"
#include "matrix_types.hpp"

#include <cstddef>
#include <vector>

DenseMatrix transpose(const DenseMatrix& m);
DenseBinaryMatrix transpose(const DenseBinaryMatrix& m);
LoadedBinarySparseBinaryMatrix transpose(const LoadedBinarySparseBinaryMatrix& m);
SparseBinaryMatrix sparsify(const DenseBinaryMatrix& m);
// DenseMatrix dense_matmul(const DenseBinaryMatrix& A, const DenseBinaryMatrix& B);
// int equal_dense(const DenseMatrix& A, const DenseMatrix& B);
int verify(const DenseMatrix correct, const std::vector<DenseMatrix>& to_test);
int verify(const DenseBinaryMatrix& a_dense, const DenseBinaryMatrix& b_dense, const DenseMatrix& to_test);
int verify(const DenseBinaryMatrix& a_dense, const DenseBinaryMatrix& b_dense, const std::vector<DenseMatrix>& to_test);
int verify(const SparseResultMatrix& correct, const SparseResultMatrix& to_test);
