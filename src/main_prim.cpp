#include <algorithm>
#include <cstddef>
#include <iostream>
#include <limits>
#include <map>
#include <vector>
#include <set>
#include <omp.h>

using DenseMatrix = std::vector<std::vector<int>>;
using DenseBinaryMatrix = std::vector<std::vector<bool>>;
using SparseRow = std::vector<size_t>;
using SparseBinaryMatrix = std::vector<SparseRow>;

size_t MAX_SIZE_T = std::numeric_limits<size_t>::max();

class Node {
public:
    size_t idx;
    std::vector<size_t> neighbours; // TODO: switch with indexes instead of references, safer
    SparseRow delta_pos, delta_neg;

    Node(size_t idx, SparseRow delta_pos, SparseRow delta_neg) : idx(idx), delta_pos(delta_pos), delta_neg(delta_neg){}
};

class Edge{
    public:
        size_t from, to, weight;
        SparseRow delta_pos, delta_neg;

        Edge(size_t from, size_t to, size_t weight, SparseRow delta_pos, SparseRow delta_neg) : from(from), to(to), weight(weight), delta_pos(delta_pos), delta_neg(delta_neg){}

        // bool operator<(Edge rhs){
        //     return this->weight < rhs.weight;
        // }
};

DenseMatrix dense_matmul(const DenseBinaryMatrix& A, const DenseMatrix& B) {
    size_t rows = A.size();
    size_t mid = A[0].size();
    size_t cols = B[0].size();
    DenseMatrix result(rows, std::vector<int>(cols, 0));
    for (size_t i = 0; i < rows; ++i) {
        for (size_t k = 0; k < mid; ++k) {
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

Edge hamming_distance_simple(const SparseBinaryMatrix& A, size_t from, size_t to){
    const SparseRow& a = A[to];
    const SparseRow& b = A[from];
    SparseRow::const_iterator it_a = a.begin();
    SparseRow::const_iterator it_a_end = a.end();
    SparseRow::const_iterator it_b = b.begin();
    SparseRow::const_iterator it_b_end = b.end();

    size_t hamming_dist = 0;
    SparseRow delta_pos;
    SparseRow delta_neg;

    while(it_a != it_a_end && it_b != it_b_end){
        if(*it_a == *it_b){
            ++it_a;
            ++it_b;
        }
        else if (*it_a < *it_b) {
            ++hamming_dist;
            delta_pos.push_back(*it_a);
            ++it_a;
        }
        else {
            ++hamming_dist;
            delta_neg.push_back(*it_b);
            ++it_b;
        }
    }

    hamming_dist += it_a_end - it_a;
    hamming_dist += it_b_end - it_b;

    for(; it_a < it_a_end; ++it_a){
        delta_pos.push_back(*it_a);
    }
    for(; it_b < it_b_end; ++it_b){
        delta_neg.push_back(*it_b);
    }

    return Edge(from, to, hamming_dist, delta_pos, delta_neg);
}

Edge hamming_distance_exponential(const SparseBinaryMatrix& A, size_t from, size_t to){
    const SparseRow& a = A[to];
    const SparseRow& b = A[from];
    SparseRow::const_iterator it_a = a.begin();
    SparseRow::const_iterator it_a_end = a.end();
    SparseRow::const_iterator it_b = b.begin();
    SparseRow::const_iterator it_b_end = b.end();

    size_t hamming_dist = 0;
    SparseRow delta_pos;
    SparseRow delta_neg;

    size_t current_jump_size = 1;

    while(it_a < it_a_end && it_b < it_b_end){
        if(*it_a == *it_b){
            current_jump_size = 1;
            ++it_a;
            ++it_b;
        }
        else if (*it_a < *it_b) {
            ++hamming_dist;
            delta_pos.push_back(*it_a);
            ++it_a;
        }
        else {
            ++hamming_dist;
            delta_neg.push_back(*it_b);
            ++it_b;
        }
    }

    hamming_dist += it_a_end - it_a;
    hamming_dist += it_b_end - it_b;

    for(; it_a < it_a_end; ++it_a){
        delta_pos.push_back(*it_a);
    }
    for(; it_b < it_b_end; ++it_b){
        delta_neg.push_back(*it_b);
    }

    return Edge(from, to, hamming_dist, delta_pos, delta_neg);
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

void compute(size_t idx, DenseMatrix& result, const DenseMatrix& B, const std::vector<int>& parent_res, const std::vector<Node>& node_list){
    const Node& active = node_list[idx];
    std::vector<int>& sum = result[idx];

    for(size_t i = 0; i < B.size(); ++i){ // maybe flip inner and outer loop? to take more advantage of the sparsity?
        const auto& b_row = B[i];
        // add parent
        sum[i] += parent_res[i];
        // A'B
        for(const auto& j : active.delta_pos){
            sum[i] += b_row[j];
        }
        for(const auto& j : active.delta_neg){
            sum[i] -= b_row[j];
        }
    }
    
    for (const auto& child_idx : active.neighbours) {
        compute(child_idx, result, B, sum, node_list);
    }
}

std::vector<Node> prim(const SparseBinaryMatrix& A){
    // a prim implmentation that starts from the 0 vector in the last row
    // and returns a directed mst with that row as the root

    size_t row_count = A.size();
    size_t start_idx = row_count-1; // index of 0 vector

    std::vector<size_t> cheapest_cost;
    cheapest_cost.reserve(row_count);
    std::vector<Edge> cheapest_edge;
    cheapest_edge.reserve(row_count);
    std::vector<Node> node_list;
    node_list.reserve(row_count);

    for(size_t i = 0; i < row_count; ++i){
        node_list.push_back(Node(i, A[i], SparseRow()));
        cheapest_cost.push_back(A[i].size());
        cheapest_edge.push_back(Edge(start_idx, i, A[i].size(), A[i], SparseRow()));
    }

    std::vector<bool> explored(row_count, false);

    cheapest_cost[start_idx] = 0;
    cheapest_edge[start_idx] = Edge(start_idx, start_idx, start_idx, SparseRow(), SparseRow());
    explored[start_idx] = true;

    for(size_t i = 0; i < row_count-1; ++i){
        size_t current_idx = row_count;
        size_t min_cost = MAX_SIZE_T;

        for (std::size_t i = 0; i < row_count; ++i) {
            if (!explored[i] && cheapest_cost[i] < min_cost) {
                min_cost = cheapest_cost[i];
                current_idx = i;
            }
        }
        explored[current_idx] = true;
        Node& current_node = node_list[current_idx];

        //update children of parent
        size_t parent = cheapest_edge[current_idx].from;
        node_list[parent].neighbours.push_back(current_idx);
        //update node with the chosen edge
        const Edge& chosenEdge = cheapest_edge[current_idx];
        current_node.delta_pos = chosenEdge.delta_pos;
        current_node.delta_neg = chosenEdge.delta_neg;

        for (size_t i = 0; i < row_count; ++i){
            if(!explored[i]){ // as the graph is complete, dont need to actually check edges
                Edge e = hamming_distance_simple(A, current_idx, i);
                size_t dist = e.weight;
                if(e.weight < cheapest_cost[i]){
                    cheapest_cost[i] = dist;
                    cheapest_edge[i] = e;
                }
            }
        }
    }

    return node_list;
}

int main() {
    std::cout << "Start!" << std::endl;

    // matrix definition, dense
    DenseBinaryMatrix A_dense = {{1,1,0,0,0},{1,1,1,0,0},{0,0,1,0,1},{0,0,1,1,1},{0,0,0,1,0}};
    DenseMatrix B_dense = {{1,1,0,0,0},{1,1,1,0,0},{0,0,1,0,1},{0,0,1,1,1},{0,0,0,1,0}};

    size_t row_count = A_dense.size();
    if(row_count == 0) {std::cerr << "Matrix A has no rows" << std::endl; return 1;} // TODO: look up how usually input gets checked
    //size_t col_count = A_dense[0].size();

    DenseMatrix B_dense_transpose = transpose(B_dense);

    // transform to sparse representation
    SparseBinaryMatrix A_sparse(row_count+1, SparseRow());       //row_count+1 for 0 row. TODO: try preallocating more space for the index rows

    for (size_t i = 0; i < row_count; ++i) {
        const std::vector<bool>& dense_row = A_dense[i];
        SparseRow& sparse_row = A_sparse[i];

        for (size_t j = 0; j < dense_row.size(); ++j) {
            if (dense_row[j] == 1) {
                sparse_row.push_back(j);
            }
        }
    }

    // add 0 row to A_sparse
    ++row_count;

    // compute the MST
    std::vector<Node> node_list = prim(A_sparse);

    // compute the matrix multiplication with the compressed matrix
    DenseMatrix C(row_count, std::vector<int>(B_dense_transpose.size(), 0));
    compute(row_count-1, C, B_dense_transpose, std::vector<int>(B_dense_transpose.size(), 0), node_list);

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
