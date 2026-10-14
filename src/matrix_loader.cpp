#include "matrix_loader.hpp"
#include <fstream>
#include <iostream>
#include <sstream>

DenseBinaryMatrix load_matrix(){
    std::fstream fin;
    SparseBinaryMatrix res;

    // Open an existing file
    fin.open("../data/matrix_5_5.csv", std::ios::in);

    DenseBinaryMatrix m;
    std::vector<bool> row;
    std::string line, word, temp;
    int col_count = 0;
    bool first = true;

    while (fin >> temp)
    {
        row.clear();
        //getline(fin, line);
        line = temp;

        std::stringstream s(line);

        while (getline(s, word, ','))
        {
            row.push_back(word == "1");
        }

        m.push_back(row);

        if (col_count != row.size()) {
            if(first){
                col_count = row.size();
                first = false;
            }
            else{
                std::cout << "Not all rows have the same length! first row: " << col_count << ", this row: " << row.size() << std::endl;
            }
        }
    }

    fin.close();
    return m;
}
