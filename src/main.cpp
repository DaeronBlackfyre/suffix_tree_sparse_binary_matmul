// main code, exectutes the matrix mutliplicatio using a kernel that uses the intersection implementations
#include "matrix_types.hpp"
#include "matrix_loader.hpp"
#include "matrix_util.hpp"
#include "multiplication_two_pointer.hpp"
#include "multiplication_exponential.hpp"
#include "multiplication_suffix_tree.hpp"

#include <cstddef>
#include <iostream>

template <typename IntersectionFunction> DenseMatrix multiply_with_intersection(const SparseBinaryMatrix& a, const SparseBinaryMatrix& b_t, IntersectionFunction intersection){
    DenseMatrix c(a.size(), std::vector<int>(b_t.size(), 0));
    for(size_t i = 0; i < a.size(); ++i){
        for (size_t j = 0; j < b_t.size(); ++j) {
            c[i][j] = intersection(a[i], b_t[j]);
        }
    }
    return c;
}

int main(int argc, char* argv[]){
    std::cout << "Start" << std::endl;
    // TODO: parse arguments

    DenseBinaryMatrix a_dense = load_matrix();
    DenseBinaryMatrix b_dense = a_dense;

    if(a_dense.empty() || b_dense.empty()){
        std::cout << "matrices are empty" << std::endl;
        return 1;
    }
    if(a_dense.size() != b_dense.at(0).size()){
        std::cout << "matrix sizes mismatch, a rows " << a_dense.size() << " b col " << b_dense.at(0).size() << std::endl;
        return 1;
    }

    SparseBinaryMatrix a_sparse = sparsify(a_dense);
    SparseBinaryMatrix b_sparse_transpose = sparsify(transpose(b_dense));

    DenseMatrix C = multiply_with_intersection(a_sparse, b_sparse_transpose, intersection_exponential);

    DenseMatrix gold = dense_matmul(a_dense, b_dense);
    int mistake_count = equal_dense(C, gold);
    if (mistake_count == 0) {
        std::cout << "Correct result!" << std::endl;
    } else if (mistake_count == -1){
        std::cout << "Sizes dont match!" << std::endl;
    }
    else {
        std::cout << "Mismatches: " << mistake_count << std::endl;
    }

    return 0;
}
