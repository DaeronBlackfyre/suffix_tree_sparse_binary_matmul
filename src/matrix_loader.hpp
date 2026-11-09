#pragma once

#include "matrix_types.hpp"
#include <fstream>
#include <iostream>
#include <sstream>
#include <cstddef>
#include <filesystem>

DenseBinaryMatrix load_matrix(size_t x, size_t y, float density);
DenseBinaryMatrix load_cluster_matrix(size_t x, size_t y, float density, float cluster_factor);

namespace matrix_io {
LoadedBinarySparseBinaryMatrix load_edge_list(
    const std::filesystem::path& file_path,
    std::size_t known_row_count = 0,
    std::size_t known_column_count = 0,
    bool undirected = false
);
}

LoadedBinarySparseBinaryMatrix generate_prefix_friendly_matrix(
    std::size_t row_count,
    std::size_t column_count,
    double density,
    std::size_t shared_prefix_length,
    std::uint64_t seed = 42
);
