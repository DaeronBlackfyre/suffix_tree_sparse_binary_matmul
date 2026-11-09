#include "matrix_loader.hpp"
#include "matrix_types.hpp"
#include <algorithm>
#include <cstddef>
#include <cstdlib>
#include <optional>
#include <random>
#include <string>
#include <unordered_set>
#include <vector>

std::optional<DenseBinaryMatrix> load_matrix_from_file(std::string filename){
    std::ifstream fin;
    SparseBinaryMatrix res;

    fin.open(filename, std::ios::in);

    if (!fin.is_open()) {
        return {};
    }

    DenseBinaryMatrix m;
    std::vector<bool> row;
    std::string line, word, temp;

    size_t col_count = 0;
    bool first = true;

    while (std::getline(fin, line)){
        row.clear();

        std::stringstream s(line);

        while (getline(s, word, ',')){
            row.push_back(word == "1");
        }

        m.push_back(row);

        if (col_count != row.size()) {
            if(first){
                col_count = row.size();
                first = false;
            }
            else{
                std::ostringstream ss;
                ss << "Not all rows have the same length! first row: " << col_count << ", this row: " << row.size();
                throw std::runtime_error(ss.str());
            }
        }
    }

    if (fin.bad()) {
        throw std::runtime_error("Error while reading matrix file: " + filename);
    }

    if (m.empty()) {
        throw std::runtime_error("Matrix file contains no data: " + filename);
    }

    fin.close();
    return m;

}

DenseBinaryMatrix generate_matrix(size_t x, size_t y, float density){
    std::random_device rd;
    std::mt19937 gen(rd());
    std::bernoulli_distribution dist(density);

    DenseBinaryMatrix m(x, std::vector<bool>(y, 0));
    for (size_t i = 0; i < x; ++i) {
        for (size_t j = 0; j < y; ++j) {
            m[i][j] = dist(gen);
        }
    }

    return m;
}

DenseBinaryMatrix generate_cluster_matrix(size_t x, size_t y, float density, size_t n){
    struct Cell{
        size_t x, y;

        size_t dist(Cell c){
            return std::abs(static_cast<int>(c.x) - static_cast<int>(x)) + std::abs(static_cast<int>(c.y) - static_cast<int>(y));
        }
    };

    size_t cells = x*y*density;
    size_t average_cell_count = cells/n;
    size_t min_dist = average_cell_count;

    std::random_device rd;
    std::mt19937 gen(rd());
    std::uniform_int_distribution<size_t> dist_x(0,x-1);
    std::uniform_int_distribution<size_t> dist_y(0,y-1);

    DenseBinaryMatrix m(x, std::vector<bool>(y, 0));

    std::vector<Cell> centers;
    for (size_t i = 0; i < n; ++i){
        bool too_close = true;
        size_t retries = 0;
        Cell center_candidate;
        while (too_close && retries++ < 10) {// TODO: replace with some constant
            center_candidate.x = dist_x(gen);
            center_candidate.y = dist_y(gen);
            too_close = false;
            for (const auto& c : centers) {
                if(center_candidate.dist(c) < min_dist){
                    too_close = true;
                    break;
                }
            }
        }
        centers.push_back(center_candidate);
    }

    for (const auto& center : centers) {
        std::vector<Cell> neighbours(1,center);
        neighbours.reserve(average_cell_count);
        std::uniform_int_distribution<size_t> rand(0,neighbours.size()-1);
        for (size_t i = 0; i < average_cell_count && !neighbours.empty(); ++i) { // TODO: vary cell sizes
            rand.param(
                std::uniform_int_distribution<size_t>::param_type(
                    0, neighbours.size() - 1
                )
            );
            size_t index = rand(gen);
            Cell cell = neighbours.at(index);
            neighbours.erase(neighbours.begin()+index);
            if(m.at(cell.x).at(cell.y)){
                continue;
            }
            m.at(cell.x).at(cell.y) = 1;
            
            if(cell.x > 0 && !m.at(cell.x-1).at(cell.y)){
                neighbours.push_back(Cell(cell.x-1, cell.y));
            }
            if(cell.x + 1 < x && !m.at(cell.x+1).at(cell.y)){
                neighbours.push_back(Cell(cell.x+1, cell.y));
            }
            if(cell.y > 0 && !m.at(cell.x).at(cell.y-1)){
                neighbours.push_back(Cell(cell.x, cell.y-1));
            }
            if(cell.y + 1 < y && !m.at(cell.x).at(cell.y+1)){
                neighbours.push_back(Cell(cell.x, cell.y+1));
            }
        }
    }

    return m;
}

void store_matrix(const DenseBinaryMatrix& m, std::string filename){
    std::fstream fout;

    // opens an existing csv file or creates a new file.
    fout.open(filename, std::ios::out | std::ios::app);

    for (size_t i = 0; i < m.size(); ++i) {
        for (size_t j = 0; j < m[i].size()-1; ++j) {
            fout << m[i][j] << ", ";
        }
        fout << m[i][m[i].size()-1] << '\n';
    }
}

DenseBinaryMatrix load_matrix(size_t x, size_t y, float density){
    size_t cluster_count = 1;
    std::string filename = "../data/matrix_" + std::to_string(x) + '_' + std::to_string(y) + '_' + std::to_string(density) + '_' + std::to_string(cluster_count) + ".csv";
    std::cout << "Loading matrix: " << filename << std::endl;

    std::optional<DenseBinaryMatrix> opt_binary_matrix = load_matrix_from_file(filename);

    if(opt_binary_matrix.has_value()){
        return opt_binary_matrix.value();
    }
    else {
        DenseBinaryMatrix m = generate_matrix(x, y, density);
        store_matrix(m, filename);
        return m;
    }
}

DenseBinaryMatrix load_cluster_matrix(size_t x, size_t y, float density, float cluster_factor){
    std::string filename = "../data/matrix_" + std::to_string(x) + '_' + std::to_string(y) + '_' + std::to_string(density) + '_' + std::to_string(cluster_factor) + ".csv";
    std::cout << "Loading matrix: " << filename << std::endl;

    std::optional<DenseBinaryMatrix> opt_binary_matrix = load_matrix_from_file(filename);

    if(opt_binary_matrix.has_value()){
        return opt_binary_matrix.value();
    }
    else {
        DenseBinaryMatrix m = generate_cluster_matrix(x, y, density, cluster_factor);
        store_matrix(m, filename);
        return m;
    }
}




namespace matrix_io {

void validate_dimensions(
    std::size_t row_count,
    std::size_t column_count
) {
    if (row_count == 0 || column_count == 0) {
        throw std::runtime_error("Matrix dimensions must be non-zero.");
    }
}

void normalize_rows(SparseBinaryMatrix& rows) {
    for (SparseRow& row : rows) {
        std::sort(row.begin(), row.end());
        row.erase(std::unique(row.begin(), row.end()), row.end());
    }
}

// Loads a Matrix Market coordinate-format matrix.
// Nonzero values are treated as binary ones.
// Matrix Market indices are one-based.
LoadedBinarySparseBinaryMatrix load_matrix_market(
    const std::filesystem::path& file_path
) {
    std::ifstream input(file_path);

    if (!input.is_open()) {
        throw std::runtime_error(
            "Could not open Matrix Market file: " + file_path.string()
        );
    }

    std::string line;
    std::string banner;

    if (!std::getline(input, banner)) {
        throw std::runtime_error("Matrix Market file is empty.");
    }

    std::istringstream banner_stream(banner);

    std::string matrix_type;
    std::string storage_format;
    std::string field_type;
    std::string symmetry_type;

    banner_stream >> matrix_type
                  >> storage_format
                  >> field_type
                  >> symmetry_type;

    if (matrix_type != "%%MatrixMarket" ||
        storage_format != "matrix" ||
        field_type == "" ||
        symmetry_type == "") {
        throw std::runtime_error("Invalid Matrix Market header.");
    }

    if (banner.find("coordinate") == std::string::npos) {
        throw std::runtime_error(
            "Only Matrix Market coordinate format is supported."
        );
    }

    const bool symmetric = symmetry_type == "symmetric";

    if (symmetry_type != "general" &&
        symmetry_type != "symmetric" &&
        symmetry_type != "skew-symmetric" &&
        symmetry_type != "hermitian") {
        throw std::runtime_error("Unsupported Matrix Market symmetry type.");
    }

    // Skip comments and blank lines before the dimensions.
    std::size_t row_count = 0;
    std::size_t column_count = 0;
    std::size_t declared_nonzero_count = 0;
    bool dimensions_found = false;

    while (std::getline(input, line)) {
        if (line.empty() || line[0] == '%') {
            continue;
        }

        std::istringstream dimensions_stream(line);

        if (!(dimensions_stream >> row_count
                               >> column_count
                               >> declared_nonzero_count)) {
            throw std::runtime_error("Invalid Matrix Market dimensions.");
        }

        dimensions_found = true;
        break;
    }

    if (!dimensions_found) {
        throw std::runtime_error("Matrix Market dimensions not found.");
    }

    validate_dimensions(row_count, column_count);

    SparseBinaryMatrix rows(row_count);

    for (std::size_t entry = 0;
         entry < declared_nonzero_count;
         ++entry) {

        if (!std::getline(input, line)) {
            throw std::runtime_error(
                "Unexpected end of Matrix Market file."
            );
        }

        if (line.empty() || line[0] == '%') {
            --entry;
            continue;
        }

        std::istringstream entry_stream(line);

        std::size_t row_index = 0;
        std::size_t column_index = 0;

        if (!(entry_stream >> row_index >> column_index)) {
            throw std::runtime_error("Invalid Matrix Market entry.");
        }

        if (row_index == 0 || row_index > row_count ||
            column_index == 0 || column_index > column_count) {
            throw std::runtime_error(
                "Matrix Market index is outside matrix dimensions."
            );
        }

        // Convert from one-based to zero-based indices.
        --row_index;
        --column_index;

        rows[row_index].push_back(column_index);

        if (symmetric && row_index != column_index) {
            if (row_index >= column_count ||
                column_index >= row_count) {
                throw std::runtime_error(
                    "Invalid symmetric matrix dimensions."
                );
            }

            rows[column_index].push_back(row_index);
        }
    }

    normalize_rows(rows);

    return {
        row_count,
        column_count,
        std::move(rows)
    };
}

// Loads an edge-list file.
// Each non-comment line must contain two zero-based vertex indices.
// Optional dimensions preserve isolated vertices.
LoadedBinarySparseBinaryMatrix load_edge_list(
    const std::filesystem::path& file_path,
    std::size_t known_row_count,
    std::size_t known_column_count,
    bool undirected
) {
    std::cout << "Load edge list: " << file_path << std::endl;
    std::ifstream input(file_path);

    if (!input.is_open()) {
        throw std::runtime_error(
            "Could not open edge-list file: " + file_path.string()
        );
    }

    struct Edge {
        std::size_t source;
        std::size_t destination;
    };

    std::vector<Edge> edges;

    std::size_t maximum_row_index = 0;
    std::size_t maximum_column_index = 0;
    bool has_edges = false;

    std::string line;

    while (std::getline(input, line)) {
        if (line.empty() ||
            line[0] == '#' ||
            line[0] == '%') {
            continue;
        }

        std::istringstream line_stream(line);

        std::size_t source = 0;
        std::size_t destination = 0;

        if (!(line_stream >> source >> destination)) {
            throw std::runtime_error(
                "Invalid edge-list line: " + line
            );
        }

        // Ignore optional edge weights or additional columns.
        if (source == std::numeric_limits<std::size_t>::max() ||
            destination == std::numeric_limits<std::size_t>::max()) {
            throw std::runtime_error("Edge index is too large.");
        }

        edges.push_back({source, destination});

        maximum_row_index = std::max(maximum_row_index, source);
        maximum_column_index = std::max(maximum_column_index, destination);
        has_edges = true;
    }

    if (!has_edges && (known_row_count == 0 || known_column_count == 0)) {
        throw std::runtime_error(
            "Cannot infer dimensions from an empty edge list."
        );
    }

    const std::size_t inferred_row_count =
        has_edges ? maximum_row_index + 1 : 0;

    const std::size_t inferred_column_count =
        has_edges ? maximum_column_index + 1 : 0;

    const std::size_t row_count =
        std::max(known_row_count, inferred_row_count);

    const std::size_t column_count =
        std::max(known_column_count, inferred_column_count);

    validate_dimensions(row_count, column_count);

    SparseBinaryMatrix rows(row_count);

    for (const Edge& edge : edges) {
        if (edge.source >= row_count ||
            edge.destination >= column_count) {
            throw std::runtime_error(
                "Edge index exceeds supplied matrix dimensions."
            );
        }

        rows[edge.source].push_back(edge.destination);

        if (undirected && edge.source != edge.destination) {
            if (edge.destination >= row_count ||
                edge.source >= column_count) {
                throw std::runtime_error(
                    "Cannot symmetrize a non-square matrix."
                );
            }

            rows[edge.destination].push_back(edge.source);
        }
    }

    normalize_rows(rows);

    return {
        row_count,
        column_count,
        std::move(rows)
    };
}

} // namespace matrix_io

DenseBinaryMatrix to_dense_binary(
    const LoadedBinarySparseBinaryMatrix& matrix
) {
    DenseBinaryMatrix dense(
        matrix.row_count,
        std::vector<bool>(matrix.column_count, false)
    );

    for (std::size_t row = 0; row < matrix.row_count; ++row) {
        for (std::size_t column : matrix.rows[row]) {
            if (column >= matrix.column_count) {
                throw std::runtime_error("Invalid sparse matrix index.");
            }

            dense[row][column] = true;
        }
    }

    return dense;
}

// Convert sparse representation to your integer matrix type.
DenseMatrix to_dense_matrix(
    const LoadedBinarySparseBinaryMatrix& matrix
) {
    DenseMatrix dense(
        matrix.row_count,
        std::vector<int>(matrix.column_count, 0)
    );

    for (std::size_t row = 0; row < matrix.row_count; ++row) {
        for (std::size_t column : matrix.rows[row]) {
            if (column >= matrix.column_count) {
                throw std::runtime_error("Invalid sparse matrix index.");
            }

            dense[row][column] = 1;
        }
    }

    return dense;
}

// Convert your existing dense binary representation to sparse.
SparseBinaryMatrix sparsify(const DenseBinaryMatrix& matrix) {
    if (matrix.empty() || matrix.front().empty()) {
        throw std::invalid_argument("Dense matrix must not be empty.");
    }

    const std::size_t column_count = matrix.front().size();

    SparseBinaryMatrix sparse(matrix.size());

    for (std::size_t row = 0; row < matrix.size(); ++row) {
        if (matrix[row].size() != column_count) {
            throw std::invalid_argument("Dense matrix must be rectangular.");
        }

        for (std::size_t column = 0; column < column_count; ++column) {
            if (matrix[row][column]) {
                sparse[row].push_back(column);
            }
        }
    }

    return sparse;
}





LoadedBinarySparseBinaryMatrix generate_prefix_friendly_matrix(
    std::size_t row_count,
    std::size_t column_count,
    double density,
    std::size_t shared_prefix_length,
    std::uint64_t seed
) {
    if (row_count == 0 || column_count == 0) {
        throw std::invalid_argument(
            "Matrix dimensions must be non-zero."
        );
    }

    if (!std::isfinite(density) || density < 0.0 || density > 1.0) {
        throw std::invalid_argument(
            "Density must be between 0.0 and 1.0."
        );
    }

    if (shared_prefix_length > column_count) {
        throw std::invalid_argument(
            "Shared prefix cannot exceed the column count."
        );
    }

    const std::size_t nonzeros_per_row =
        static_cast<std::size_t>(
            std::round(density * static_cast<double>(column_count))
        );

    if (shared_prefix_length > nonzeros_per_row) {
        throw std::invalid_argument(
            "Shared prefix cannot exceed the number of nonzeros per row."
        );
    }

    const std::size_t remaining_columns =
        column_count - shared_prefix_length;

    const std::size_t random_entries_per_row =
        nonzeros_per_row - shared_prefix_length;

    if (random_entries_per_row > remaining_columns) {
        throw std::invalid_argument(
            "Not enough remaining columns for the requested density."
        );
    }

    std::cout << "Loading matrix: row_count " << row_count << ", column_count " 
        << column_count << ", density " << density << ", shared_prefix_length " 
        << shared_prefix_length << ", seed " << 42 << std::endl;

    std::mt19937_64 generator(seed);

    SparseBinaryMatrix rows(row_count);

    for (std::size_t row_index = 0;
         row_index < row_count;
         ++row_index) {

        SparseRow& row = rows[row_index];
        row.reserve(nonzeros_per_row);

        // Add the shared prefix.
        for (std::size_t column_index = 0;
             column_index < shared_prefix_length;
             ++column_index) {

            row.push_back(column_index);
        }

        // Select random, unique columns for the remaining entries.
        // Floyd's algorithm samples without replacement in O(k) expected
        // time, where k is the number of selected entries.
        std::unordered_set<std::size_t> selected_columns;
        selected_columns.reserve(random_entries_per_row);

        const std::size_t first_candidate =
            remaining_columns - random_entries_per_row;

        for (std::size_t candidate_index = first_candidate;
             candidate_index < remaining_columns;
             ++candidate_index) {

            std::uniform_int_distribution<std::size_t> distribution(
                0,
                candidate_index
            );

            const std::size_t selected_index = distribution(generator);

            if (!selected_columns.insert(selected_index).second) {
                selected_columns.insert(candidate_index);
            }
        }

        for (std::size_t selected_index : selected_columns) {
            row.push_back(shared_prefix_length + selected_index);
        }

        // Only the random tail needs sorting.
        std::sort(
            row.begin() + static_cast<std::ptrdiff_t>(shared_prefix_length),
            row.end()
        );
    }

    return LoadedBinarySparseBinaryMatrix{
        row_count,
        column_count,
        std::move(rows)
    };
}
