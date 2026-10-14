#include <algorithm>
#include <cstddef>
#include <iostream>
#include <map>
#include <vector>
#include <set>
#include <omp.h>

using DenseMatrix = std::vector<std::vector<int>>;
using DenseBinaryMatrix = std::vector<std::vector<bool>>;
using SparseRow = std::vector<size_t>;
using SparseBinaryMatrix = std::vector<SparseRow>;

class Delta {
    public:
    SparseRow delta_pos, delta_neg;

    Delta(SparseRow pos, SparseRow neg) : delta_pos(pos), delta_neg(neg){}
};

class Node {
public:
    size_t idx;
    std::vector<Node*> neighbours;
    Delta deltas;

    Node(size_t idx, SparseRow x) : idx(idx), deltas(x, SparseRow()){}
};

class Edge{
    public:
        size_t row_idx_a, row_idx_b, weight;
        // std::vector<size_t> deltas(0); // TODO: look more into how to immediately store the deltas

        Edge(size_t row_idx_a, size_t row_idx_b, size_t weight) : row_idx_a(row_idx_a), row_idx_b(row_idx_b), weight(weight){}

        // bool operator<(Edge rhs){
        //     return this->weight < rhs.weight;
        // }
};

DenseMatrix dense_matmul(const DenseBinaryMatrix& A, const DenseBinaryMatrix& B) {
    size_t rows = A.size();
    size_t mid = A[0].size();
    size_t cols = B[0].size();
    DenseMatrix result(rows, std::vector<int>(cols, 0));
    for (size_t i = 0; i < rows; ++i) {
        for (size_t k = 0; k < mid; ++k) {
            if(A[i][k] == 0)
                continue;
            for (size_t j = 0; j < cols; ++j) {
                result[i][j] += A[i][k] * B[k][j];
            }
        }
    }
    return result;
}

int equal_dense(const DenseMatrix& A, const DenseMatrix& B) {
    int count = 0;
    if (A.size() != B.size()) return -1;
    for (size_t i = 0; i < A.size(); ++i) {
        if (A[i].size() != B[i].size()) return -1;
        for (size_t j = 0; j < A[i].size(); ++j) {
            if (A[i][j] != B[i][j]) ++count;
        }
    }
    return count;
}

DenseMatrix transpose(const DenseMatrix& M){
    size_t row_count = M.size();
    size_t col_count = M[0].size();
    DenseMatrix T(col_count, std::vector<int>(row_count));

    for(size_t i = 0; i < row_count; ++i){
        for (size_t j = 0; j < col_count; ++j) {
            T[j][i] = M[i][j];
        }
    }
    
    return T;
}

DenseBinaryMatrix transpose(const DenseBinaryMatrix& M){
    size_t row_count = M.size();
    size_t col_count = M[0].size();
    DenseBinaryMatrix T(col_count, std::vector<bool>(row_count));

    for(size_t i = 0; i < row_count; ++i){
        for (size_t j = 0; j < col_count; ++j) {
            T[j][i] = M[i][j];
        }
    }
    
    return T;
}

size_t get_representative(std::vector<size_t>& rep_list, size_t idx){
    if(rep_list[idx] == idx){
        return idx;
    }
    else{
        rep_list[idx] = get_representative(rep_list, rep_list[idx]);
        return rep_list[idx];
    }
}

size_t hamming_distance_simple(const SparseRow& a, const SparseRow& b){
    SparseRow::const_iterator it_a = a.begin();
    SparseRow::const_iterator it_a_end = a.end();
    SparseRow::const_iterator it_b = b.begin();
    SparseRow::const_iterator it_b_end = b.end();

    size_t hamming_dist = 0;

    while(it_a != it_a_end && it_b != it_b_end){
        if(*it_a == *it_b){
            ++it_a;
            ++it_b;
        }
        else if (*it_a < *it_b) {
            ++hamming_dist;
            ++it_a;
        }
        else {
            ++hamming_dist;
            ++it_b;
        }
    }

    hamming_dist += it_a_end - it_a;
    hamming_dist += it_b_end - it_b;

    return hamming_dist;
}

size_t binary_search(const SparseRow& a, size_t t, size_t l, int r){
    // returns the index of a with value t, if not found returns the index of the first element that is larger than t
    size_t m = l;
    while (l <= r){
        m = l + (r-l)/2;
        if(a[m] < t){
            l = m+1;
        }
        else if (a[m] > t) {
            r = m-1; // if m==0 r might be negative, so use signed type for r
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

size_t hamming_distance_exponential(const SparseRow& a, const SparseRow& b){
    size_t hamming_dist = 0;

    size_t idx_a = 0;
    size_t idx_b = 0;
    while (idx_a < a.size() && idx_b < b.size()) {
        if(a[idx_a] < b[idx_b]){
            size_t old_idx_a = idx_a;
            idx_a = exponential_search(a, b[idx_b], idx_a);
            hamming_dist += idx_a - old_idx_a;
        }
        else if (a[idx_a] > b[idx_b]) {
            size_t old_idx_b = idx_b;
            idx_b = exponential_search(b, a[idx_a], idx_b);
            hamming_dist += idx_b - old_idx_b;
        }
        else {
            ++idx_a;
            ++idx_b;
        }
    }

    hamming_dist += a.size() - idx_a;
    hamming_dist += b.size() - idx_b;

    return hamming_dist;
}

size_t intersection_search_simple(const SparseRow& a, const SparseRow& b){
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

size_t intersection_search_exponential(const SparseRow& a, const SparseRow& b){
    size_t intersection_count = 0;

    size_t idx_a = 0;
    size_t idx_b = 0;

    while (idx_a < a.size() && idx_b < b.size()) {
        if(a[idx_a] < b[idx_b]){
            size_t old_idx_a = idx_a;
            idx_a = exponential_search(a, b[idx_b], idx_a);
        }
        else if (a[idx_a] > b[idx_b]) {
            size_t old_idx_b = idx_b;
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

Delta subtract_sparse_rows(const SparseRow& a, const SparseRow& b){
    SparseRow::const_iterator it_a = a.begin();
    SparseRow::const_iterator it_a_end = a.end();
    SparseRow::const_iterator it_b = b.begin();
    SparseRow::const_iterator it_b_end = b.end();

    SparseRow delta_pos;
    SparseRow delta_neg;

    while(it_a != it_a_end && it_b != it_b_end){
        if(*it_a == *it_b){
            ++it_a;
            ++it_b;
        }
        else if (*it_a < *it_b) {
            delta_pos.push_back(*it_a);
            ++it_a;
        }
        else {
            delta_neg.push_back(*it_b);
            ++it_b;
        }
    }

    while(it_a != it_a_end){
        delta_pos.push_back(*it_a);
        ++it_a;
    }
    while(it_b != it_b_end){
        delta_neg.push_back(*it_b);
        ++it_b;
    }

    return Delta(delta_pos, delta_neg);
}

void root_mst(const SparseBinaryMatrix& A_sparse, Node& active, const Node& parent){
    active.deltas = subtract_sparse_rows(A_sparse[active.idx], A_sparse[parent.idx]); // could be sped up if I compute the delta to all children at the same time?
    size_t original_size = active.neighbours.size();
    for (size_t i = 0; i < original_size-1; ++i) {
        if(active.neighbours[i] == &parent){
            active.neighbours[i] = active.neighbours.back();
        }
        root_mst(A_sparse, *active.neighbours[i], active);
    }
    active.neighbours.pop_back();
}

void root_mst(const SparseBinaryMatrix& A_sparse, const Node& root){
    size_t size = root.neighbours.size();
    for (size_t i = 0; i < size; ++i) {
        root_mst(A_sparse, *root.neighbours[i], root);
    }
}

void compute(const Node& active, DenseMatrix& result, const SparseBinaryMatrix& B_transpose, const std::vector<int>& parent_res){
    size_t idx = active.idx;
    std::vector<int>& sum = result[idx];

    for(size_t i = 0; i < B_transpose.size(); ++i){
        const auto& b_col = B_transpose[i];
        // add parent
        sum[i] += parent_res[i];
        // A'B
        sum[i] += intersection_search_exponential(active.deltas.delta_pos, b_col);
        sum[i] -= intersection_search_exponential(active.deltas.delta_neg, b_col);
    }
    
    for (const auto& child : active.neighbours) {
        compute(*child, result, B_transpose, sum); // TODO: replace by iterative version to avoid overflowing call stack
    }
}

SparseBinaryMatrix sparsify(const DenseBinaryMatrix& m){
    SparseBinaryMatrix A_sparse(m.size(), SparseRow());       //row_count+1 for 0 row. TODO: try preallocating more space for the index rows

    for (size_t i = 0; i < m.size(); ++i) {
        const std::vector<bool>& dense_row = m[i];
        SparseRow& sparse_row = A_sparse[i];

        for (size_t j = 0; j < dense_row.size(); ++j) {
            if (dense_row[j] == 1) {
                sparse_row.push_back(j);
            }
        }
    }
    return A_sparse;
}

int main() {
    std::cout << "Start! kruskal, intersection search, exponential" << std::endl;

    // matrix definition, dense
    DenseBinaryMatrix A_dense = {{1,1,0,0,0},{1,1,1,0,0},{0,0,1,0,1},{0,0,1,1,1},{0,0,0,1,0}};
    DenseBinaryMatrix B_dense = {{1,1,0,0,0},{1,1,1,0,0},{0,0,1,0,1},{0,0,1,1,1},{0,0,0,1,0}};

    size_t row_count = A_dense.size();
    if(row_count == 0) {std::cerr << "Matrix A has no rows" << std::endl; return 1;} // TODO: look up how usually input gets checked
    //size_t col_count = A_dense[0].size();

    DenseBinaryMatrix B_dense_transpose = transpose(B_dense);

    // transform to sparse representation
    SparseBinaryMatrix A_sparse = sparsify(A_dense);
    SparseBinaryMatrix B_sparse_transpose = sparsify(B_dense_transpose);

    // add 0 row to A_sparse
    A_sparse.reserve(A_sparse.size()+1);//TODO: do this directly in init
    A_sparse.push_back(SparseRow());
    ++row_count;

    // compute the MST
    std::vector<Edge> edges;
    edges.reserve(row_count*(row_count-1)/2);
    for (size_t i = 0; i < row_count; ++i) {
        const SparseRow& row = A_sparse[i];
        
        for (size_t j = i+1; j < row_count; ++j) { // i+1 to avoid i==j
            size_t dist = hamming_distance_exponential(row, A_sparse[j]);
            edges.push_back(Edge(i,j,dist));
        }
    }

    std::vector<Node> mst;
    std::vector<size_t> rep_list;
    mst.reserve(row_count); rep_list.reserve(row_count);
    for(size_t i = 0; i < row_count; ++i){
        mst.push_back(Node(i, A_sparse[i]));
        rep_list.push_back(i);
    }

    std::sort(edges.begin(), edges.end(), [](const Edge& lhs, const Edge& rhs){return lhs.weight < rhs.weight;});

    size_t edges_in_mst_count = 0;
    for(const auto& edge : edges){
        size_t u = edge.row_idx_a;
        size_t v = edge.row_idx_b;
        Node& u_node = mst[u];
        Node& v_node = mst[v];
        size_t u_rep = get_representative(rep_list, u);
        size_t v_rep = get_representative(rep_list, v);
        if(u_rep != v_rep){
            rep_list[u_rep] = v_rep;
            v_node.neighbours.push_back(&u_node);
            u_node.neighbours.push_back(&v_node);
            ++edges_in_mst_count;
            if(edges_in_mst_count >= row_count-1){
                break;
            }
        }
    }

    Node& root = mst[row_count-1]; // 0 row as root, needed for the qualities outlined in the paper
    root_mst(A_sparse, root);

    // compute the matrix multiplication with the compressed matrix
    DenseMatrix C(row_count, std::vector<int>(B_dense_transpose.size(), 0));
    compute(root, C, B_sparse_transpose, std::vector<int>(B_dense_transpose.size(), 0));

    C.pop_back(); // removing the 0 row that was added to A sparse
    --row_count;

    // check result
    DenseMatrix gold = dense_matmul(A_dense, B_dense);
    int mistake_count = equal_dense(C, gold);
    if (mistake_count == 0) {
        std::cout << "Correct result!" << std::endl;
    } else if (mistake_count == -1){
        std::cout << "Sizes dont match!" << std::endl;
    }
    else {
        std::cout << "Mismatches: " << mistake_count << std::endl;
    }

    return 0;
}
