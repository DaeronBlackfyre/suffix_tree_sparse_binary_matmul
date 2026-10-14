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
