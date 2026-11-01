// main code, exectutes the matrix mutliplicatio using a kernel that uses the intersection implementations
#include "matrix_types.hpp"
#include "matrix_loader.hpp"
#include "matrix_util.hpp"
#include "multiplication_two_pointer.hpp"
#include "multiplication_exponential.hpp"
#include "multiplication_suffix_tree.hpp"
#include "multiplication_suffix_array.hpp"

#include <chrono>
#include <cstddef>
#include <iostream>

int main(/*int argc, char* argv[]*/){
    std::cout << "Start" << std::endl;
    // TODO: parse arguments

    size_t m = 1024*10, n = 1024*3, p = 1024*2;
    float density = 0.0001;

    std::cout << "Config: m: " << m << ", n: " << n << ", p: " << p << ", density: " << density << std::endl;

    DenseBinaryMatrix a_dense = load_matrix(m, n, density);
    DenseBinaryMatrix b_dense = load_matrix(n, p, density);

    if(a_dense.empty() || b_dense.empty()){
        std::cout << "matrices are empty" << std::endl;
        return 1;
    }
    if(a_dense.at(0).size() != b_dense.size()){
        std::cout << "matrix sizes mismatch, a rows " << a_dense.at(0).size() << " b col " << b_dense.size() << std::endl;
        return 1;
    }

    SparseBinaryMatrix a_sparse = sparsify(a_dense);
    SparseBinaryMatrix b_sparse_transpose = sparsify(transpose(b_dense));

    auto start_two_pointer = std::chrono::high_resolution_clock::now();
    DenseMatrix c_dense_two_pointer = multiply_two_pointer(a_sparse, b_sparse_transpose);
    auto stop_two_pointer = std::chrono::high_resolution_clock::now();
    std::cout << "Two pointer: " << duration_cast<std::chrono::milliseconds>(stop_two_pointer - start_two_pointer).count() << "ms" << std::endl;

    auto start_exponential = std::chrono::high_resolution_clock::now();
    DenseMatrix c_dense_exponential = multiply_exponential(a_sparse, b_sparse_transpose);
    auto stop_exponential = std::chrono::high_resolution_clock::now();
    std::cout << "Exponential: " << duration_cast<std::chrono::milliseconds>(stop_exponential - start_exponential).count() << "ms" << std::endl;

    auto start_suffix_tree = std::chrono::high_resolution_clock::now();
    DenseMatrix c_dense_suffix_tree = multiply_suffix_tree(a_sparse, b_sparse_transpose);
    auto stop_suffix_tree = std::chrono::high_resolution_clock::now();
    std::cout << "Suffix Tree: " << duration_cast<std::chrono::milliseconds>(stop_suffix_tree - start_suffix_tree).count() << "ms" << std::endl;

    auto start_suffix_array = std::chrono::high_resolution_clock::now();
    DenseMatrix c_dense_suffix_array = multiply_suffix_array(a_sparse, b_sparse_transpose);
    auto stop_suffix_array = std::chrono::high_resolution_clock::now();
    std::cout << "Suffix Tree: " << duration_cast<std::chrono::milliseconds>(stop_suffix_array - start_suffix_array).count() << "ms" << std::endl;

    verify(a_dense, b_dense, {c_dense_two_pointer, c_dense_exponential, c_dense_suffix_tree, c_dense_suffix_array});

    return 0;
}
