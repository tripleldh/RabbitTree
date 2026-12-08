#pragma once

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace rabbit_tree {

struct Placement {
    int child = -1;
    double distal = 0, pendant = 0;
};

struct TreeNode {
    int parent;
    std::vector<int> children;
    std::string name;
    double length = 0;
};

// CCPhylo emits one Newick with safe TSV labels. The node IDs assigned by
// this parser are preorder IDs, so both DP passes are sequential memory scans.
struct BackboneTree {
    std::vector<TreeNode> nodes;
    std::map<std::string, int> tips;

    static BackboneTree read(const std::string& path) {
        std::ifstream input(path);
        std::ostringstream buffer;
        buffer << input.rdbuf();
        const std::string data = buffer.str();
        BackboneTree tree;
        std::vector<int> stack;
        size_t pos = 0;
        auto peek = [&] {
            while (pos < data.size() && std::isspace(static_cast<unsigned char>(data[pos]))) ++pos;
            return pos < data.size() ? data[pos] : '\0';
        };
        auto label = [&] {
            const size_t start = pos;
            while (pos < data.size() && (std::isalnum(static_cast<unsigned char>(data[pos])) ||
                   data[pos] == '_' || data[pos] == '.' || data[pos] == '-')) ++pos;
            return data.substr(start, pos - start);
        };
        bool expect_child = true;
        while (true) {
            char token = peek();
            int id;
            if (expect_child) {
                int parent = stack.empty() ? -1 : stack.back();
                id = int(tree.nodes.size());
                tree.nodes.push_back({parent, {}, {}, 0});
                if (parent >= 0) tree.nodes[parent].children.push_back(id);
                if (token == '(') { ++pos; stack.push_back(id); continue; }
                tree.nodes[id].name = label();
                if (tree.nodes[id].name.empty() || !tree.tips.emplace(tree.nodes[id].name, id).second)
                    throw std::runtime_error("Missing or duplicate leaf in DNJ tree");
            } else if (token == ')' && !stack.empty()) {
                ++pos;
                id = stack.back();
                stack.pop_back();
                peek();
                tree.nodes[id].name = label();
            } else {
                throw std::runtime_error("Malformed DNJ tree");
            }
            if (peek() == ':') {
                const char* begin = data.c_str() + ++pos;
                char* end = nullptr;
                const double length = std::strtod(begin, &end);
                if (end == begin || !std::isfinite(length) || length < 0)
                    throw std::runtime_error("Invalid DNJ branch length");
                tree.nodes[id].length = length;
                pos = size_t(end - data.c_str());
            }
            token = peek();
            if (stack.empty()) {
                if (token != ';') throw std::runtime_error("Truncated or invalid DNJ output");
                ++pos;
                if (peek()) throw std::runtime_error("Multiple trees in DNJ output");
                return tree;
            }
            expect_child = token == ',';
            if (expect_child) ++pos;
        }
    }

    int add_node(int parent, const std::string& name, double length) {
        const int id = int(nodes.size());
        nodes.push_back({parent, {}, name, length});
        if (parent >= 0) nodes[parent].children.push_back(id);
        return id;
    }

    void attach(const std::vector<Placement>& placements, const std::vector<std::string>& names) {
        std::map<int, std::map<double, std::vector<size_t>>> grouped;
        for (size_t i = 0; i < placements.size(); ++i) grouped[placements[i].child][placements[i].distal].push_back(i);
        for (const auto& edge : grouped) {
            const int child = edge.first, parent = nodes.at(child).parent;
            const double length = nodes[child].length;
            int current = child;
            double previous = 0;
            for (const auto& group : edge.second) {
                const double distal = group.first;
                int vertex = current;
                if (distal == length && length > 0) {
                    vertex = parent;
                } else if (distal != 0 || nodes[current].children.empty()) {
                    vertex = add_node(-1, "", 0);
                    nodes[vertex].children.push_back(current);
                    nodes[current].parent = vertex;
                    nodes[current].length = distal - previous;
                    current = vertex;
                    previous = distal;
                }
                for (auto index : group.second) add_node(vertex, names[index], placements[index].pendant);
            }
            nodes[current].length = length - previous;
            nodes[current].parent = parent;
            auto& children = nodes[parent].children;
            *std::find(children.begin(), children.end(), child) = current;
        }
    }

    std::string newick() const {
        std::ostringstream out;
        out << std::setprecision(17);
        struct Cursor { int id; size_t next; };
        std::vector<Cursor> stack{{0, 0}};
        while (!stack.empty()) {
            auto& cursor = stack.back();
            const auto& node = nodes[cursor.id];
            if (cursor.next < node.children.size()) {
                out << (cursor.next ? ',' : '(');
                const int child = node.children[cursor.next++];
                stack.push_back({child, 0});
            } else {
                if (!node.children.empty()) out << ')';
                out << node.name;
                if (node.parent >= 0) out << ':' << node.length;
                stack.pop_back();
            }
        }
        out << ';';
        return out.str();
    }

    void write(const std::string& path) const {
        std::ofstream out(path);
        out << newick() << "\n";
        out.close();
        if (!out) throw std::runtime_error("Cannot write placed tree");
    }
};

// Moments of (observed query distance - distance to this node), weighted
// by inverse squared observed distance. Shifting the origin along an arc
// subtracts its length from the mean and preserves centered squared error.
struct Residuals {
    long double weight = 0, mean = 0, error = 0;

    void add(Residuals other, double arc = 0) {
        if (!other.weight) return;
        other.mean -= arc;
        if (!weight) { *this = other; return; }
        const long double total = weight + other.weight, delta = other.mean - mean;
        error += other.error + delta * delta * weight * other.weight / total;
        mean += delta * other.weight / total;
        weight = total;
    }
};

struct PlacementScratch {
    std::vector<size_t> order;
    std::vector<Residuals> inside, outside;

    Placement fit(const BackboneTree& tree, const std::vector<int>& tips, const std::vector<double>& d) {
        // APPLES-2 FM observations: all within 0.2, plus the nearest 25.
        for (size_t i = 0; i < d.size(); ++i) if (d[i] == 0) return {tips[i], 0, 0};
        order.resize(d.size());
        std::iota(order.begin(), order.end(), 0);
        const size_t min_count = std::min<size_t>(25, order.size());
        auto by_distance = [&](size_t a, size_t b) { return d[a] == d[b] ? a < b : d[a] < d[b]; };
        if (min_count < order.size()) std::nth_element(order.begin(), order.begin() + min_count, order.end(), by_distance);
        inside.assign(tree.nodes.size(), {});
        outside.assign(tree.nodes.size(), {});
        for (size_t rank = 0; rank < order.size(); ++rank) {
            size_t i = order[rank];
            if (rank >= min_count && d[i] > .2) continue;
            inside[tips[i]] = {1.L / (static_cast<long double>(d[i]) * d[i]), d[i], 0};
        }
        for (size_t id = tree.nodes.size(); id-- > 1;) {
            const auto& node = tree.nodes[id];
            inside[node.parent].add(inside[id], node.length);
        }
        Placement best;
        long double best_error = std::numeric_limits<long double>::infinity();
        for (size_t id = 1; id < tree.nodes.size(); ++id) {
            const auto& node = tree.nodes[id];
            Residuals above = outside[node.parent];
            for (int sibling : tree.nodes[node.parent].children) if (size_t(sibling) != id)
                above.add(inside[sibling], tree.nodes[sibling].length);
            outside[id].add(above, node.length);
            const Residuals& below = inside[id];
            if (!above.weight || !below.weight) continue;
            const long double length = node.length, total = above.weight + below.weight;
            auto consider = [&](long double x, long double p) {
                const long double a = below.mean - x - p, b = above.mean - (length - x) - p;
                const long double sse = below.error + above.error + below.weight * a * a + above.weight * b * b;
                if (sse < best_error) {
                    best_error = sse;
                    best = {int(id), double(x), double(p)};
                }
            };
            const long double x = (below.mean - above.mean + length) / 2;
            const long double p = (below.mean + above.mean - length) / 2;
            // Preserve the original APPLES-2 nonnegative-branch convention.
            // If both unrestricted coordinates violate bounds, use that
            // endpoint with zero pendant length. The choice matters in trees
            // with weak distance signal and is observable in the placements.
            const long double sum = below.weight * below.mean + above.weight * above.mean;
            if (p < 0) {
                if (x < 0 || x > length) consider(std::clamp(x, 0.L, length), 0);
                else consider(std::clamp((below.weight * below.mean - above.weight * (above.mean - length)) / total,
                                         0.L, length), 0);
            } else if (x < 0) {
                consider(0, std::max(0.L, (sum - above.weight * length) / total));
            } else if (x > length) {
                consider(length, std::max(0.L, (sum - below.weight * length) / total));
            } else consider(x, p);
        }
        if (best.child < 0) throw std::runtime_error("No supported placement edge");
        return best;
    }
};

}  // namespace rabbit_tree
