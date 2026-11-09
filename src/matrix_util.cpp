#include "matrix_util.hpp"
#include "matrix_types.hpp"
#include <iostream>
#include <chrono>
#include <algorithm>

DenseMatrix transpose(const DenseMatrix& m){
    size_t row_count = m.size();
    size_t col_count = m[0].size();
    DenseMatrix T(col_count, std::vector<int>(row_count));

    for(size_t i = 0; i < row_count; ++i){
        for (size_t j = 0; j < col_count; ++j) {
            T[j][i] = m[i][j];
        }
    }
    
    return T;
}

DenseBinaryMatrix transpose(const DenseBinaryMatrix& m){
    size_t row_count = m.size();
    size_t col_count = m[0].size();
    DenseBinaryMatrix T(col_count, std::vector<bool>(row_count));

    for(size_t i = 0; i < row_count; ++i){
        for (size_t j = 0; j < col_count; ++j) {
            T[j][i] = m[i][j];
        }
    }
    
    return T;
}

LoadedBinarySparseBinaryMatrix transpose(const LoadedBinarySparseBinaryMatrix& m){
    SparseBinaryMatrix t(m.column_count, std::vector<size_t>());

    for(size_t i = 0; i < m.rows.size(); ++i){
        for (size_t j = 0; j < m.rows[i].size(); ++j) {
            t[m.rows[i][j]].push_back(i);
        }
    }
    
    return LoadedBinarySparseBinaryMatrix(m.column_count, m.row_count, t);
}

DenseMatrix dense_matmul(const DenseBinaryMatrix& A, const DenseBinaryMatrix& B) {
    size_t rows = A.size();
    size_t mid = A[0].size();
    size_t cols = B[0].size();
    DenseMatrix result(rows, std::vector<int>(cols, 0));
    for (size_t i = 0; i < rows; ++i) {
        for (size_t k = 0; k < mid; ++k) {
            if(A[i][k] == 0)
                continue;
            for (size_t j = 0; j < cols; ++j) {
                result[i][j] += A[i][k] * B[k][j];
            }
        }
    }
    return result;
}

int equal_dense(const DenseMatrix& A, const DenseMatrix& B) {
    int count = 0;
    if (A.size() != B.size()) return -1;
    for (size_t i = 0; i < A.size(); ++i) {
        if (A[i].size() != B[i].size()) return -1;
        for (size_t j = 0; j < A[i].size(); ++j) {
            if (A[i][j] != B[i][j]) ++count;
        }
    }
    return count;
}

void verify(const DenseBinaryMatrix& a_dense, const DenseBinaryMatrix& b_dense, const DenseMatrix& to_test){
    DenseMatrix correct = dense_matmul(a_dense, b_dense);
    int mistake_count = equal_dense(to_test, correct);
    if (mistake_count == 0) {
        std::cout << "Correct result!" << std::endl;
    } else if (mistake_count == -1){
        std::cout << "Sizes dont match!" << std::endl;
    }
    else {
        std::cout << "Mismatches: " << mistake_count << std::endl;
    }
}

void verify(const DenseMatrix correct, const std::vector<DenseMatrix>& to_test){
    for (const auto& t : to_test) {
        int mistake_count = equal_dense(t, correct);
        if (mistake_count == 0) {
            std::cout << "Correct result!" << std::endl;
        } else if (mistake_count == -1){
            std::cout << "Sizes dont match!" << std::endl;
        }
        else {
            std::cout << "Mismatches: " << mistake_count << std::endl;
        }
    }
}

void verify(const DenseBinaryMatrix& a_dense, const DenseBinaryMatrix& b_dense, const std::vector<DenseMatrix>& to_test){
    auto start_dense = std::chrono::high_resolution_clock::now();
    const DenseMatrix correct = dense_matmul(a_dense, b_dense);
    auto stop_dense = std::chrono::high_resolution_clock::now();
    std::cout << "Dense: " << duration_cast<std::chrono::milliseconds>(stop_dense - start_dense).count() << "ms" << std::endl;
    verify(correct, to_test);
}
