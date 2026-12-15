// main code, exectutes the matrix mutliplicatio using a kernel that uses the intersection implementations
#include "matrix_types.hpp"
#include "matrix_loader.hpp"
#include "matrix_util.hpp"
#include "multiplication_suffix_array_parallel.hpp"
#include "multiplication_two_pointer.hpp"
#include "multiplication_exponential.hpp"
#include "multiplication_suffix_tree.hpp"
#include "multiplication_suffix_array.hpp"

#include "omp.h"

#include <chrono>
#include <iostream>
#include <libsais.h>

#include "libsais.hpp"



struct CmdArgsOptions {
    bool help = false;
    int m = 0;
    int n = 0;
    int p = 0;
    double density = 0;
    int shared_prefix_length = 1;
};

void printHelp(const char* programName) {
    std::cout
        << "Usage: " << programName << " <m> <n> <p> <density> [options]\n\n"
        << "Arguments:\n"
        << "  m                       M dimension (>0)\n"
        << "  n                       N dimension (>0)\n"
        << "  p                       P dimension (>0)\n"
        << "  density                 Density of 1s in the matrices (0 < density < 1)\n\n"
        << "Options:\n"
        << "  -h, --help              Display this help message\n"
        << "  --prefix_length <number> Specify the number of consecutive 1s (>=1)\n";
}

int parseInteger(const std::string& value, const std::string& name) {
    std::size_t parsedCharacters = 0;
    int result;

    try {
        result = std::stoi(value, &parsedCharacters);
    }
    catch (...) {
        throw std::runtime_error("Invalid integer for " + name + ": " + value);
    }

    if (parsedCharacters != value.size()) {
        throw std::runtime_error("Invalid integer for " + name + ": " + value);
    }

    return result;
}

double parseDouble(const std::string& value, const std::string& name) {
    std::size_t parsedCharacters = 0;
    double result;

    try {
        result = std::stod(value, &parsedCharacters);
    }
    catch (...) {
        throw std::runtime_error("Invalid number for " + name + ": " + value);
    }

    if (parsedCharacters != value.size()) {
        throw std::runtime_error("Invalid number for " + name + ": " + value);
    }

    return result;
}

CmdArgsOptions parseArguments(int argc, char* argv[]) {
    CmdArgsOptions options;

    int positionalIndex = 0;

    for (int index = 1; index < argc; ++index) {
        std::string argument = argv[index];

        if (argument == "--help" || argument == "-h") {
            options.help = true;
        }
        else if (argument == "--prefix_length") {
            if (index + 1 >= argc) {
                throw std::runtime_error("Missing value for --prefix_length");
            }

            options.shared_prefix_length = parseInteger(argv[++index], "--prefix_length");
        }
        else if (!argument.empty() && argument[0] == '-') {
            throw std::runtime_error("Unknown option: " + argument);
        }
        else {
            switch (positionalIndex) {
                case 0:
                    options.m = parseInteger(argument, "m");
                    break;
                case 1:
                    options.n = parseInteger(argument, "n");
                    break;
                case 2:
                    options.p = parseInteger(argument, "p");
                    break;
                case 3:
                    options.density = parseDouble(argument, "density");
                    break;
                default:
                    throw std::runtime_error("Too many positional arguments");
            }

            ++positionalIndex;
        }
    }

    if (options.help) {
        return options;
    }

    if (positionalIndex != 4) {
        throw std::runtime_error(
            "Expected 4 positional arguments: <m> <n> <p> <density>"
        );
    }

    if (options.m <= 0 || options.n <= 0 || options.p <= 0) {
        throw std::runtime_error("m, n and p must be greater than 0");
    }

    if (options.density <= 0.0 || options.density >= 1.0) {
        throw std::runtime_error("Density must be between 0 and 1 (exclusive)");
    }

    if (options.shared_prefix_length < 1) {
        throw std::runtime_error("prefix_length must be >= 1");
    }

    return options;
}

int main(int argc, char* argv[]){
    std::cout << "Start" << std::endl;
    CmdArgsOptions args = parseArguments(argc, argv);
    if(args.help){
        printHelp(argv[0]);
        return 0;
    }
    
    #pragma omp parallel
    {
        #pragma omp single
        std::cout << "Amount of threads: " << omp_get_num_threads() << std::endl;
    }

    // size_t m = 1024*4, n = 1024*4, p = 1024*4;
    // float density = 0.01;
    // float cluster_factor = 0;

    // std::cout << "Config: m: " << m << ", n: " << n << ", p: " << p << ", density: " << density << ", cluster_factor: " << cluster_factor << std::endl;

    // DenseBinaryMatrix a_dense = load_matrix(m, n, density);
    // DenseBinaryMatrix b_dense = load_matrix(n, p, density);

    // if(a_dense.empty() || b_dense.empty()){
    //     std::cout << "matrices are empty" << std::endl;
    //     return 1;
    // }
    // if(a_dense.at(0).size() != b_dense.size()){
    //     std::cout << "matrix sizes mismatch, a rows " << a_dense.at(0).size() << " b col " << b_dense.size() << std::endl;
    //     return 1;
    // }

    // SparseBinaryMatrix a_sparse = sparsify(a_dense);
    // SparseBinaryMatrix b_sparse_transpose = sparsify(transpose(b_dense));

    // LoadedSparseBinaryMatrix amazon =
    //     matrix_io::load_edge_list("data/amazon0312.txt"); // too large for my memory

    // LoadedSparseBinaryMatrix web =
    //     matrix_io::load_edge_list("data/web-Google.txt"); // cant hold the resulting matrix in memory. TODO: pass col amount to computations so that they can init result matrix with proper col amount

    // LoadedBinarySparseBinaryMatrix wiki =
    //     matrix_io::load_edge_list("data/wiki-Vote.txt");

    // LoadedSparseBinaryMatrix roads =
    //     matrix_io::load_edge_list("data/roadNet-CA.txt"); // resulting matrix also too large

    LoadedBinarySparseBinaryMatrix a_prefix_friendly = generate_prefix_friendly_matrix(args.m, args.n, args.density, args.shared_prefix_length);
    LoadedBinarySparseBinaryMatrix b_prefix_friendly_transpose = generate_prefix_friendly_matrix(args.p, args.n, args.density, args.shared_prefix_length);

    const LoadedBinarySparseBinaryMatrix& a_sparse = a_prefix_friendly;
    const LoadedBinarySparseBinaryMatrix b_sparse_transpose = b_prefix_friendly_transpose;//transpose(prefix_friendly).rows;
    std::cout << "A" << " x " << "B" << std::endl;

    // auto start_two_pointer = std::chrono::high_resolution_clock::now();
    // SparseResultMatrix c_res_two_pointer = multiply_two_pointer(a_sparse, b_sparse_transpose);
    // auto stop_two_pointer = std::chrono::high_resolution_clock::now();
    // std::cout << "Two pointer: " << duration_cast<std::chrono::milliseconds>(stop_two_pointer - start_two_pointer).count() << "ms" << std::endl;

    auto start_two_pointer_parallel = std::chrono::high_resolution_clock::now();
    SparseResultMatrix c_res_two_pointer_parallel = multiply_two_pointer_parallel(a_sparse, b_sparse_transpose);
    auto stop_two_pointer_parallel = std::chrono::high_resolution_clock::now();
    std::cout << "Two pointer parallel: " << duration_cast<std::chrono::milliseconds>(stop_two_pointer_parallel - start_two_pointer_parallel).count() << "ms" << std::endl;
    // std::cout << "verify: " << verify(c_res_two_pointer, c_res_two_pointer_parallel) << std::endl;

    // auto start_exponential = std::chrono::high_resolution_clock::now();
    // SparseResultMatrix c_res_exponential = multiply_exponential(a_sparse, b_sparse_transpose);
    // auto stop_exponential = std::chrono::high_resolution_clock::now();
    // std::cout << "Exponential: " << duration_cast<std::chrono::milliseconds>(stop_exponential - start_exponential).count() << "ms" << std::endl;
    // std::cout << "verify: " << verify(c_res_two_pointer, c_res_exponential) << std::endl;

    auto start_exponential_parallel = std::chrono::high_resolution_clock::now();
    SparseResultMatrix c_res_exponential_parallel = multiply_exponential_parallel(a_sparse, b_sparse_transpose);
    auto stop_exponential_parallel = std::chrono::high_resolution_clock::now();
    std::cout << "Exponential parallel: " << duration_cast<std::chrono::milliseconds>(stop_exponential_parallel - start_exponential_parallel).count() << "ms" << std::endl;
    // std::cout << "verify: " << verify(c_res_two_pointer, c_res_exponential_parallel) << std::endl;

    // auto start_suffix_tree = std::chrono::high_resolution_clock::now();
    // DenseMatrix c_dense_suffix_tree = multiply_suffix_tree(a_sparse, b_sparse_transpose);
    // auto stop_suffix_tree = std::chrono::high_resolution_clock::now();
    // std::cout << "Suffix Tree: " << duration_cast<std::chrono::milliseconds>(stop_suffix_tree - start_suffix_tree).count() << "ms" << std::endl;

    // auto start_suffix_array = std::chrono::high_resolution_clock::now();
    // SparseResultMatrix c_res_suffix_array = multiply_suffix_array(a_sparse, b_sparse_transpose);
    // auto stop_suffix_array = std::chrono::high_resolution_clock::now();
    // std::cout << "Suffix Array: " << duration_cast<std::chrono::milliseconds>(stop_suffix_array - start_suffix_array).count() << "ms" << std::endl;
    // std::cout << "verify: " << verify(c_res_two_pointer, c_res_suffix_array) << std::endl;

    auto start_suffix_array_parallel = std::chrono::high_resolution_clock::now();
    SparseResultMatrix c_res_suffix_array_parallel = multiply_suffix_array_parallel(a_sparse, b_sparse_transpose);
    auto stop_suffix_array_parallel = std::chrono::high_resolution_clock::now();
    std::cout << "Suffix Array parallel: " << duration_cast<std::chrono::milliseconds>(stop_suffix_array_parallel - start_suffix_array_parallel).count() << "ms" << std::endl;
    // std::cout << "verify: " << verify(c_res_two_pointer, c_res_suffix_array_parallel) << std::endl;

    auto start_libsais = std::chrono::high_resolution_clock::now();
    SparseResultMatrix c_res_libsais = multiply_libsais(a_sparse, b_sparse_transpose, omp_get_num_threads());
    auto stop_libsais = std::chrono::high_resolution_clock::now();
    std::cout << "Libsais: " << duration_cast<std::chrono::milliseconds>(stop_libsais - start_libsais).count() << "ms" << std::endl;
    // std::cout << "verify: " << verify(c_res_two_pointer, c_res_libsais) << std::endl;

    return 0;
}
