// main code, exectutes the matrix mutliplicatio using a kernel that uses the intersection implementations
#include "matrix_types.hpp"
#include "matrix_loader.hpp"
#include "matrix_util.hpp"
#include "multiplication_two_pointer.hpp"
#include "multiplication_exponential.hpp"
#include "multiplication_suffix_tree.hpp"

#include <cstddef>
#include <iostream>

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

    DenseMatrix c_dense_two_pointer = multiply_two_pointer(a_sparse, b_sparse_transpose);
    DenseMatrix c_dense_exponential = multiply_exponential(a_sparse, b_sparse_transpose);
    DenseMatrix c_dense_suffix_tree = multiply_suffix_tree(a_sparse, b_sparse_transpose);

    verify(a_dense, b_dense, c_dense_two_pointer);
    verify(a_dense, b_dense, c_dense_exponential);
    verify(a_dense, b_dense, c_dense_suffix_tree);

    return 0;
}
