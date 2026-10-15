#include "multiplication_suffix_tree.hpp"
#include "matrix_types.hpp"
#include <cstddef>
#include <map>

size_t intersection_suffix_tree(const SparseRow& a, const SparseRow& b){
    //kind of shows the basic idea, should not actually be used

    std::map<int, int> suffix_tree;
    int terminal = -1;
    for (size_t i = 0; i < b.size()-1; ++i) {
        suffix_tree[b[i]] = b[i+1];
    }
    suffix_tree[b.size()-1] = terminal;

    size_t intersection_count = 0;
    size_t i = 0;
    while (i < a.size()) {
        std::map<int, int>::iterator f = suffix_tree.find(a[i]);
        if(suffix_tree.end() == f){
            ++i;
        }
        else {
            ++intersection_count;
            ++i;
        }
    }

    return intersection_count;
}
