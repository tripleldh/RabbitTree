#pragma once

// Hangs Sketch-group subtrees at their representatives in a tree of
// representatives.
//
// The Sketch stage writes group_trees.tsv with one rooted Newick per group of
// several members. The tree of representatives (after likelihood refinement)
// holds one leaf per group; each such leaf is replaced by its group's subtree
// and keeps its own branch as the branch that carries the whole group. Only
// labels directly after '(' or ',' are leaves, so inserted text is never
// rescanned.
#include <cstdlib>
#include <fstream>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace rabbit_tree {

struct GroupTrees {
    std::vector<std::string> representatives;                     // in file order
    std::unordered_map<std::string, std::string> newick;          // by representative, without the closing ';'
    std::unordered_map<std::string, size_t> size;
};

inline GroupTrees read_group_trees(const std::string& path) {
    std::ifstream input(path);
    std::string line;
    if (!input || !std::getline(input, line) || line != "representative\tsize\tnewick") throw std::runtime_error("Unexpected group tree header in " + path);
    GroupTrees groups;
    while (std::getline(input, line)) {
        const size_t first = line.find('\t'), second = first == std::string::npos ? first : line.find('\t', first + 1);
        if (second == std::string::npos || line.find('\t', second + 1) != std::string::npos) throw std::runtime_error("Malformed group tree row in " + path);
        const std::string representative = line.substr(0, first), count = line.substr(first + 1, second - first - 1);
        std::string newick = line.substr(second + 1);
        const char* blank = " \t\r\n\v\f";
        newick.erase(0, newick.find_first_not_of(blank));
        newick.erase(newick.find_last_not_of(blank) + 1);
        if (newick.empty() || newick.back() != ';') throw std::runtime_error("Group tree of " + representative + " is not terminated");
        newick.pop_back();
        char* end = nullptr;
        const long members = std::strtol(count.c_str(), &end, 10);
        if (count.empty() || *end || members < 0) throw std::runtime_error("Malformed group size in " + path);
        if (!groups.newick.count(representative)) groups.representatives.push_back(representative);
        groups.newick[representative] = newick; groups.size[representative] = size_t(members);
    }
    return groups;
}

// The tree with every group in place of its representative. `grafted`
// receives their number; a group whose representative is not a leaf of the
// tree is an error.
inline std::string graft_groups(const std::string& tree, const GroupTrees& groups, size_t* grafted = nullptr) {
    auto blank = [](char c) { return c == ' ' || c == '\t' || c == '\n' || c == '\r' || c == '\v' || c == '\f'; };
    auto label = [&](char c) { return !blank(c) && c != '(' && c != ')' && c != ',' && c != ':' && c != ';' && c != '[' && c != ']'; };
    std::string out;
    out.reserve(tree.size());
    std::set<std::string> used;
    for (size_t i = 0; i < tree.size();) {
        const char c = tree[i];
        out.push_back(c); ++i;
        if (c != '(' && c != ',') continue;
        size_t begin = i;
        while (begin < tree.size() && blank(tree[begin])) ++begin;
        size_t end = begin;
        while (end < tree.size() && label(tree[end])) ++end;
        if (end == begin) continue;
        const std::string name = tree.substr(begin, end - begin);
        const auto group = groups.newick.find(name);
        out.append(tree, i, begin - i);
        if (group == groups.newick.end()) out += name;
        else { out += group->second; used.insert(name); }
        i = end;
    }
    if (used.size() != groups.newick.size()) {
        std::set<std::string> missing;
        for (const auto& item : groups.newick) if (!used.count(item.first)) missing.insert(item.first);
        throw std::runtime_error(std::to_string(missing.size()) + " group representatives are not leaves of the tree, e.g. " + *missing.begin());
    }
    if (grafted) *grafted = used.size();
    return out;
}

}  // namespace rabbit_tree
