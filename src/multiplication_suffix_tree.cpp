#include "multiplication_suffix_tree.hpp"
#include "matrix_types.hpp"
#include <cstddef>
#include <vector>


class Node{
public:
    size_t parent_id, depth, represents_start_offset;
    std::vector<size_t> represents;
    std::vector<size_t> children_ids;

    Node(size_t parent, size_t depth, std::vector< size_t> represents) : parent_id(parent), depth(depth), represents_start_offset(0), represents(represents){}
};

size_t insert(const std::vector<size_t> suffix, size_t suffix_offset, std::vector<Node>& tree){
    // inserts the given suffix into the tree, returns the index of the inserted leaf
    size_t current_id = 0;
    size_t i_suffix = suffix_offset;
    bool found_match = true;
    while (found_match){
        found_match = false;
        for (size_t i_child = 0; i_child < tree[current_id].children_ids.size(); ++i_child) {
            size_t child_id = tree[current_id].children_ids[i_child];
            size_t i_represents = 0;
            size_t offset = tree[child_id].represents_start_offset;
            std::vector<size_t>& represents = tree[child_id].represents;

            // look for child that contains suffix
            while(offset+i_represents < represents.size() && i_suffix < suffix.size() && represents[offset+i_represents] == suffix[i_suffix]){
                //found a child that starts with the same chars
                ++i_represents;
                ++i_suffix;
                found_match = true;
            }

            if(found_match){
                if(offset+i_represents == represents.size()){
                    if(i_suffix == suffix.size()){
                        // child represents matches rest of suffix, found exact match
                        return child_id;
                    }
                    // child matches suffix, but suffix is longer than represented, suffix will be child or grandchild of that leaf
                    current_id = child_id;
                    break;
                }
                else {
                    // child matches at least the start of suffix, need to insert new node between and leaf node with rest of suffix
                    size_t new_id = tree.size();
                    tree.push_back(Node(
                        current_id, 
                        tree[current_id].depth+i_represents, 
                        std::vector<size_t>(tree[child_id].represents.begin()+offset, tree[child_id].represents.begin()+offset+i_represents)));

                    // update parents
                    // tree[new_id].parent_id = current_id; // in ctor
                    tree[child_id].parent_id = new_id;

                    // update children
                    tree[new_id].children_ids.push_back(child_id);
                    tree[current_id].children_ids[i_child] = new_id; // make parent point to new child instead

                    // update represents
                    // tree[new_id].represents = std::vector<size_t>(tree[child_id].represents.begin()+offset, tree[child_id].represents.begin()+offset+i_represents); // in ctor
                    tree[child_id].represents_start_offset += i_represents; // removing entries now used by new node

                    if(i_suffix == suffix.size()){
                        // new node already fully represents suffix
                        return new_id;
                    }
                    // add new leaf with rest of suffix
                    size_t leaf_id = new_id+1;
                    tree.push_back(Node(
                        new_id, 
                        tree[new_id].depth + suffix.size() - i_suffix, 
                        std::vector<size_t>(suffix.begin() + i_suffix, suffix.end())));
                    tree[new_id].children_ids.push_back(leaf_id);
                    return leaf_id;
                }
            }
            // else: not part of this child, look at next child
        }
    }
    // none of the childrens suffixes matches: add new leaf
    size_t leaf_id = tree.size();
    tree.push_back(Node(
        current_id, 
        tree[current_id].depth + suffix.size() - i_suffix, 
        std::vector<size_t>(suffix.begin() + i_suffix, suffix.end())));
    tree[current_id].children_ids.push_back(leaf_id);
    return leaf_id;
}

void add_to_tree(const SparseBinaryMatrix& m, std::vector<Node>& tree, std::vector<std::vector<size_t>>& leaves){
    for (size_t row_id = 0; row_id < m.size(); ++row_id) {
        std::vector<size_t> row_leaves;
        for (size_t suffix_start = 0; suffix_start < m[row_id].size(); ++suffix_start) {
            size_t leaf_id = insert(m[row_id], suffix_start, tree);
            row_leaves.push_back(leaf_id);
        }
        leaves.push_back(row_leaves);
    }
}

size_t lca(size_t a, size_t b, const std::vector<Node>& tree){
    while(true){
        if (tree[a].depth == 0 || tree[b].depth == 0) { // TODO: test how this affects performance
            return 0;
        }
        else if(a == b){
            return b;
        }
        else if(tree[a].depth < tree[b].depth){
            b = tree[b].parent_id;
        }
        else {
            a = tree[a].parent_id;
        }
    }
}

size_t lcp(size_t a, size_t b, const std::vector<Node>& tree){
    return tree[lca(a,b,tree)].depth;
}

size_t multiply_row_col(const SparseRow& a, const SparseRow& b, const std::vector<size_t>& a_leaves, const std::vector<size_t>& b_leaves, const std::vector<Node>& tree){
    size_t sum = 0;

    size_t a_it = 0, b_it = 0;
    while(a_it < a_leaves.size() && b_it < b_leaves.size()){
        size_t t = lcp(a_leaves[a_it], b_leaves[b_it], tree);
        if(t == 0){
            // prefixes dont match -> advance "smaller" string
            if(a[a_it] < b[b_it]){
                ++a_it;
            }
            else {
                ++b_it;
            }
        }
        else {
            // found a prefix match, advance both by the length
            sum += t;
            a_it += t;
            b_it += t;
        }
    }

    return sum;
}

DenseMatrix multiply_suffix_tree(const SparseBinaryMatrix& a, const SparseBinaryMatrix& b_t){
    std::vector<Node> tree(1, Node(0, 0, std::vector<size_t>()));
    std::vector<std::vector<size_t>> a_leaves, b_leaves;
    
    add_to_tree(a, tree, a_leaves);
    add_to_tree(b_t, tree, b_leaves);

    DenseMatrix res;

    for(size_t i = 0; i < a_leaves.size(); ++i){
        std::vector<int> res_row;
        for(size_t j = 0; j < b_leaves.size(); ++j){
            res_row.push_back(multiply_row_col(a[i], b_t[j], a_leaves[i], b_leaves[j], tree));
        }
        res.push_back(res_row);
    }

    return res;
}
