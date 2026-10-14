#include "matrix_loader.hpp"
#include <fstream>
#include <iostream>
#include <sstream>

DenseBinaryMatrix load_matrix(){
    std::ifstream fin;
    SparseBinaryMatrix res;
    std::string filename = "../data/matrix_5_5.csv";

    fin.open(filename, std::ios::in);

    if (!fin.is_open()) {
        throw std::runtime_error("Could not open matrix file: " + filename);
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
