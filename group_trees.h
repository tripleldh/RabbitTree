#pragma once

// Sketch groups as local problems. Assemblies inside one BinDash threshold
// group are close relatives: their subtree is built from within-group
// distances (shared flank positions or BinDash), rooted by least-squares
// placement of the nearest outside lineage, and then hung at the group's one
// representative in the tree of representatives.
#include "placement.h"

#include <fstream>
#include <functional>

namespace rabbit_tree {

// The unrooted tree `t` rerooted on the edge above `child`, `distal` away from
// `child`. Degree-two nodes created by the old root are suppressed.
inline BackboneTree rerooted(const BackboneTree& t, int child, double distal) {
    const int parent = t.nodes.at(child).parent;
    if (parent < 0) throw std::invalid_argument("The root has no parent edge");
    const double edge = t.nodes[child].length;
    distal = std::clamp(distal, 0.0, edge);
    auto between = [&](int u, int v) { return t.nodes[v].parent == u ? t.nodes[v].length : t.nodes[u].length; };
    BackboneTree out;
    out.add_node(-1, "", 0);
    struct Item { int node, from, parent; double length; };
    std::vector<Item> stack{{parent, child, 0, edge - distal}, {child, parent, 0, distal}};
    while (!stack.empty()) {
        Item item = stack.back();
        stack.pop_back();
        std::vector<int> onward;
        for (;;) {
            onward.clear();
            const auto& node = t.nodes[item.node];
            if (node.parent >= 0 && node.parent != item.from) onward.push_back(node.parent);
            for (int c : node.children) if (c != item.from) onward.push_back(c);
            if (onward.size() != 1) break;
            item.length += between(item.node, onward[0]);
            item.from = item.node;
            item.node = onward[0];
        }
        if (onward.empty()) {
            out.tips[t.nodes[item.node].name] = out.add_node(item.parent, t.nodes[item.node].name, item.length);
            continue;
        }
        const int id = out.add_node(item.parent, "", item.length);
        for (int w : onward) stack.push_back({w, item.node, id, between(item.node, w)});
    }
    return out;
}

// Replaces the leaf `leaf` of `tree` by the rooted tree `group`. The leaf's own
// branch becomes the branch that carries the whole group.
inline void graft(BackboneTree& tree, int leaf, const BackboneTree& group) {
    tree.nodes.at(leaf).name.clear();
    std::vector<std::pair<int, int>> stack;
    for (int c : group.nodes.at(0).children) stack.push_back({c, leaf});
    while (!stack.empty()) {
        const auto item = stack.back();
        stack.pop_back();
        const auto& node = group.nodes[item.first];
        const int id = tree.add_node(item.second, node.name, node.length);
        for (int c : node.children) stack.push_back({c, id});
    }
}

using GroupDnj = std::function<BackboneTree(const std::vector<std::string>&, const std::vector<double>&)>;

// `lower` holds the strictly lower triangle row by row. `outside[j]` is the
// distance from the nearest outside lineage to member j (empty: leave the tree
// unrooted, as CCPhylo wrote it). Two members need no DNJ.
inline BackboneTree group_tree(const std::vector<std::string>& names, const std::vector<double>& lower,
                               const std::vector<double>& outside, const GroupDnj& dnj) {
    const size_t m = names.size();
    if (m < 2 || lower.size() != m * (m - 1) / 2) throw std::invalid_argument("Invalid group distances");
    if (m == 2) {
        BackboneTree two;
        two.add_node(-1, "", 0);
        for (size_t i = 0; i < 2; ++i) two.tips[names[i]] = two.add_node(0, names[i], lower[0] / 2);
        return two;
    }
    BackboneTree tree = dnj(names, lower);
    if (outside.empty()) return tree;
    if (outside.size() != m) throw std::invalid_argument("Outside distances do not match the group");
    std::vector<int> tips;
    for (const auto& name : names) tips.push_back(tree.tips.at(name));
    PlacementScratch scratch;
    const Placement where = scratch.fit(tree, tips, outside);
    return rerooted(tree, where.child, where.distal);
}

// Group subtrees are rooted: an unrooted refined tree in `path` is rooted by
// least-squares placement of the nearest outside lineage, exactly as the
// group's DNJ tree was. `outside_file` lists `name<TAB>distance` for every leaf.
inline void root_by_outside(const std::string& path, const std::string& outside_file) {
    auto tree = BackboneTree::read(path);
    std::ifstream input(outside_file);
    if (!input) throw std::runtime_error("Cannot read " + outside_file);
    std::vector<int> tips;
    std::vector<double> distances;
    for (std::string line; std::getline(input, line);) {
        const auto tab = line.find('\t');
        if (line.empty() || tab == std::string::npos) throw std::runtime_error("Malformed outside distances");
        tips.push_back(tree.tips.at(line.substr(0, tab)));
        distances.push_back(std::stod(line.substr(tab + 1)));
    }
    if (tips.size() != tree.tips.size()) throw std::runtime_error("Outside distances do not cover every leaf");
    PlacementScratch scratch;
    const Placement where = scratch.fit(tree, tips, distances);
    tree = rerooted(tree, where.child, where.distal);
    std::ofstream output(path);
    output << tree.newick() << '\n';
    output.close();
    if (!output) throw std::runtime_error("Cannot write rooted tree");
}

}  // namespace rabbit_tree
