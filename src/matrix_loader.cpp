#include "matrix_loader.hpp"
#include "matrix_types.hpp"
#include <optional>
#include <random>
#include <string>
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

void store_matrix(const DenseBinaryMatrix& m, std::string filename){
    std::fstream fout;

    // opens an existing csv file or creates a new file.
    fout.open(filename, std::ios::out | std::ios::app);

    for (size_t i = 0; i < m.size(); ++i) {
        for (size_t j = 0; j < m[i].size()-1; ++j) {
            fout << m[i][j] << ", ";
        }
        fout << m[i][m[i].size()-1] << "\n";
    }
}

DenseBinaryMatrix load_matrix(size_t x, size_t y, float density){
    std::string filename = "../data/matrix_" + std::to_string(x) + "_" + std::to_string(y) + "_" + std::to_string(density)+ ".csv";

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
