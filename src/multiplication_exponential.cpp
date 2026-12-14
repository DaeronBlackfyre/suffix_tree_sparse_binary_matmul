#include "multiplication_exponential.hpp"

size_t binary_search(const SparseRow& a, size_t t, int l, int r){
    // returns the index of a with value t, if not found returns the index of the first element that is larger than t
    int m = l;
    while (l <= r){
        m = l + (r-l)/2;
        if(a[m] < t){
            l = m+1;
        }
        else if (a[m] > t) {
            r = m-1;
        }
        else {
            return m;
        }
    }
    return l;
}

size_t exponential_search(const SparseRow& a, size_t t, size_t l){
    // returns the index of a with value t, if not found returns the index of the first element that is larger than t
    size_t size = a.size();
    size_t bound = 1;

    while(l+bound < size && a[l+bound] < t){
        bound *=2;
    }

    return binary_search(a, t, l+bound/2, std::min(l+bound, size-1));
}

size_t intersection_exponential(const SparseRow& a, const SparseRow& b){
    std::int32_t intersection_count = 0;

    size_t idx_a = 0;
    size_t idx_b = 0;

    while (idx_a < a.size() && idx_b < b.size()) {
        if(a[idx_a] < b[idx_b]){
            idx_a = exponential_search(a, b[idx_b], idx_a);
        }
        else if (a[idx_a] > b[idx_b]) {
            idx_b = exponential_search(b, a[idx_a], idx_b);
        }
        else {
            ++idx_a;
            ++idx_b;
            ++intersection_count;
        }
    }

    return intersection_count;
}

DenseMatrix multiply_exponential(const SparseBinaryMatrix& a, const SparseBinaryMatrix& b_t){
    DenseMatrix c(a.size(), std::vector<int>(b_t.size(), 0));
    for(size_t i = 0; i < a.size(); ++i){
        for (size_t j = 0; j < b_t.size(); ++j) {
            c[i][j] = intersection_exponential(a[i], b_t[j]);
        }
    }
    return c;
}

SparseResultMatrix multiply_exponential(const LoadedBinarySparseBinaryMatrix& a, const LoadedBinarySparseBinaryMatrix& b_t){
    SparseResultMatrix c(a.row_count, b_t.row_count, std::vector<SparseResultRow>(a.row_count));
    for(size_t i = 0; i < a.row_count; ++i){
        for (size_t j = 0; j < b_t.row_count; ++j) {
            std::int32_t r = intersection_exponential(a.rows[i], b_t.rows[j]);
            if(r != 0)
                c.rows[i].push_back(SparseEntry(j, r));
        }
    }
    return c;
}

SparseResultMatrix multiply_exponential_parallel(const LoadedBinarySparseBinaryMatrix& a, const LoadedBinarySparseBinaryMatrix& b_t){
    SparseResultMatrix c(a.row_count, b_t.row_count, std::vector<SparseResultRow>(a.row_count));
    #pragma omp parallel for schedule(static) // TODO: test other scheduling
    for(size_t i = 0; i < a.row_count; ++i){
        for (size_t j = 0; j < b_t.row_count; ++j) {
            std::int32_t r = intersection_exponential(a.rows[i], b_t.rows[j]);
            if(r != 0)
                c.rows[i].push_back(SparseEntry(j, r));
        }
    }
    return c;
}
