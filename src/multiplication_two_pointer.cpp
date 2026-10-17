// implementation using two pointers to find the intersections
#include "multiplication_two_pointer.hpp"

size_t intersection_two_pointer(const SparseRow& a, const SparseRow& b){
    SparseRow::const_iterator it_a = a.begin();
    SparseRow::const_iterator it_a_end = a.end();
    SparseRow::const_iterator it_b = b.begin();
    SparseRow::const_iterator it_b_end = b.end();

    size_t intersection_count = 0;

    while(it_a != it_a_end && it_b != it_b_end){
        if(*it_a < *it_b){
            ++it_a;
        }
        else if (*it_a > *it_b) {
            ++it_b;
        }
        else {
            ++it_a;
            ++it_b;
            ++intersection_count;
        }
    }

    return intersection_count;
}

DenseMatrix multiply_two_pointer(const SparseBinaryMatrix& a, const SparseBinaryMatrix& b_t){
    DenseMatrix c(a.size(), std::vector<int>(b_t.size(), 0));
    for(size_t i = 0; i < a.size(); ++i){
        for (size_t j = 0; j < b_t.size(); ++j) {
            c[i][j] = intersection_two_pointer(a[i], b_t[j]);
        }
    }
    return c;
}
