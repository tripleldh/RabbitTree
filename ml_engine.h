#pragma once

// Native site-likelihood engine for an existing complete tree. DNA (GTR) and
// protein (LG) alignments share one implementation, templated on the state
// count. The caller supplies sequences and a topology only; no reference
// tree, taxonomy or external likelihood library is consulted.
//
// Conditional vectors are float, one per rate category, each normalized by
// an exact power of two whose exponent is kept separately (Gamma is a
// mixture, so categories cannot share a scale safely). Branch-length
// derivatives use double spectral coefficients.
//
// The engine stores one message per direction of every internal edge and
// keeps them across changes of the tree: after a move only the messages that
// have a changed edge behind them are recomputed (see Engine).
#include "ml_model.h"
#include "numa_locality.h"
#include <cstdlib>
#include "placement.h"
#include <cstdint>
#include <cstring>
#include <climits>
#include <functional>
#include <memory>
#include <set>
#include <type_traits>
#include <unordered_map>
#include <omp.h>
#if defined(__AVX2__) && defined(__FMA__) && !defined(RABBIT_TREE_ML_PLAIN)
#include <immintrin.h>
#define RABBIT_TREE_ML_AVX2 1
#endif

namespace rabbit_tree { namespace ml {

constexpr double kLn2 = 0.6931471805599453;

#ifdef RABBIT_TREE_ML_AVX2
// The last few floats of a 24- or 20-float row, after its first sixteen.
template<int N> struct Lane;
template<> struct Lane<8> {
    using T = __m256;
    static T zero() { return _mm256_setzero_ps(); }
    static T load(const float* p) { return _mm256_loadu_ps(p); }
    static void store(float* p, T v) { _mm256_storeu_ps(p, v); }
    static T mul(T a, T b) { return _mm256_mul_ps(a, b); }
    static T scale(T a, __m256 factor) { return _mm256_mul_ps(a, factor); }
    static T fmadd(__m256 x, T m, T acc) { return _mm256_fmadd_ps(x, m, acc); }
    // Largest of `tail` and the running maxima `m`, four lanes wide.
    static __m128 top(T tail, __m256 m) { m = _mm256_max_ps(tail, m); return _mm_max_ps(_mm256_extractf128_ps(m, 1), _mm256_castps256_ps128(m)); }
};
template<> struct Lane<4> {
    using T = __m128;
    static T zero() { return _mm_setzero_ps(); }
    static T load(const float* p) { return _mm_loadu_ps(p); }
    static void store(float* p, T v) { _mm_storeu_ps(p, v); }
    static T mul(T a, T b) { return _mm_mul_ps(a, b); }
    static T scale(T a, __m256 factor) { return _mm_mul_ps(a, _mm256_castps256_ps128(factor)); }
    static T fmadd(__m256 x, T m, T acc) { return _mm_fmadd_ps(_mm256_castps256_ps128(x), m, acc); }
    static __m128 top(T tail, __m256 m) { return _mm_max_ps(tail, _mm_max_ps(_mm256_extractf128_ps(m, 1), _mm256_castps256_ps128(m))); }
};
// A sum of products as Coefficients::score defines it: four interleaved
// partial sums, added in index order.
inline double fold(__m256d sum) {
    alignas(32) double part[4]; _mm256_store_pd(part, sum);
    return (((0. + part[0]) + part[1]) + part[2]) + part[3];
}
#endif

struct Alignment {
    std::vector<std::string> names;
    std::vector<std::vector<uint8_t>> codes; // taxon x column
    std::vector<uint32_t> code_bits;         // code -> set of compatible states
    size_t columns = 0;
    int S = 0;

    static uint8_t dna_code(char c) {
        switch (std::toupper(static_cast<unsigned char>(c))) {
        case 'A': return 1; case 'C': return 2; case 'G': return 4; case 'T': case 'U': return 8;
        case 'R': return 5; case 'Y': return 10; case 'S': return 6; case 'W': return 9;
        case 'K': return 12; case 'M': return 3; case 'B': return 14; case 'D': return 13;
        case 'H': return 11; case 'V': return 7; case 'N': case 'X': case '?': case '-': case '.': return 15;
        default: throw std::runtime_error("Invalid DNA alignment character");
        }
    }
    static uint8_t protein_code(char c) {
        const char u = char(std::toupper(static_cast<unsigned char>(c)));
        const char* order = amino_acids();
        if (const char* hit = u ? std::strchr(order, u) : nullptr) return uint8_t(hit - order);
        switch (u) {
        case 'X': case '-': case '?': case '.': case '*': case 'U': case 'O': return 20;
        case 'B': return 21; case 'Z': return 22; case 'J': return 23;
        default: throw std::runtime_error("Invalid protein alignment character");
        }
    }
    static Alignment read(const std::string& path, bool protein) {
        std::ifstream in(path);
        if (!in) throw std::runtime_error("Cannot open alignment: " + path);
        Alignment a; a.S = protein ? 20 : 4;
        if (protein) {
            for (int i = 0; i < 20; ++i) a.code_bits.push_back(1u << i);
            a.code_bits.push_back((1u << 20) - 1);
            a.code_bits.push_back((1u << 3) | (1u << 2));   // B = D or N
            a.code_bits.push_back((1u << 5) | (1u << 6));   // Z = Q or E
            a.code_bits.push_back((1u << 9) | (1u << 10));  // J = I or L
        } else {
            a.code_bits.push_back(15);
            for (uint32_t i = 1; i < 16; ++i) a.code_bits.push_back(i);
        }
        std::string line; std::set<std::string> seen;
        while (std::getline(in, line)) {
            if (line.empty()) continue;
            if (line[0] == '>') {
                std::istringstream s(line.substr(1)); std::string name; s >> name;
                if (name.empty() || !seen.insert(name).second) throw std::runtime_error("Duplicate/empty alignment name");
                a.names.push_back(name); a.codes.emplace_back();
            } else {
                if (a.names.empty()) throw std::runtime_error("FASTA sequence without header");
                for (char c : line) if (!std::isspace(static_cast<unsigned char>(c)))
                    a.codes.back().push_back(protein ? protein_code(c) : dna_code(c));
            }
        }
        if (a.names.size() < 4) throw std::runtime_error("At least four sequences required");
        a.columns = a.codes[0].size();
        if (!a.columns) throw std::runtime_error("Empty alignment");
        for (auto& s : a.codes) if (s.size() != a.columns) throw std::runtime_error("Unequal alignment lengths");
        return a;
    }
};

struct Patterns {
    std::vector<std::vector<uint8_t>> states; // taxon x pattern
    std::vector<double> weights;
    std::vector<uint32_t> code_bits;
    size_t columns = 0;
    int S = 0;
    static Patterns make(const Alignment& a, size_t limit = 0) {
        Patterns p; p.states.resize(a.names.size()); p.code_bits = a.code_bits; p.S = a.S;
        const size_t n = limit ? std::min(limit, a.columns) : a.columns;
        std::unordered_map<std::string, size_t> ids;
        std::string key(a.names.size(), '\0');
        for (size_t c = 0; c < n; ++c) {
            const size_t column = limit ? (c * a.columns / n) : c;
            for (size_t j = 0; j < a.names.size(); ++j) key[j] = char(a.codes[j][column]);
            auto found = ids.emplace(key, p.weights.size());
            if (found.second) {
                p.weights.push_back(1);
                for (size_t j = 0; j < a.names.size(); ++j) p.states[j].push_back(uint8_t(key[j]));
            } else ++p.weights[found.first->second];
        }
        p.columns = n;
        return p;
    }
    size_t size() const { return weights.size(); }
};

struct Edge { int u, v; double length; };
struct Graph {
    std::vector<Edge> edges;
    std::vector<std::vector<int>> adj;
    std::vector<int> leaf; // node -> alignment row, or -1
    std::vector<std::string> names;
    int root = -1;
    int resolved_polytomy_edges = 0;
    int other(int e, int v) const { return edges[e].u == v ? edges[e].v : edges[e].u; }
    void rebuild() {
        adj.assign(leaf.size(), {});
        for (size_t e = 0; e < edges.size(); ++e) { adj[edges[e].u].push_back(int(e)); adj[edges[e].v].push_back(int(e)); }
        root = -1;
        for (size_t v = 0; v < leaf.size(); ++v) if (leaf[v] < 0 && !adj[v].empty()) {
            if (adj[v].size() != 3) throw std::runtime_error("Unrooted binary tree required");
            if (root < 0) root = int(v);
        }
        if (root < 0) throw std::runtime_error("No internal node");
    }
    // Multifurcations are split by zero-information (minimum-length) edges in
    // input order; the likelihood search then decides their resolution.
    static Graph read(const std::string& path, const std::vector<std::string>& names) {
        auto t = BackboneTree::read(path);
        Graph g; g.names = names; g.leaf.assign(t.nodes.size(), -1);
        std::map<std::string, int> id;
        for (size_t i = 0; i < names.size(); ++i) id.emplace(names[i], int(i));
        if (id.size() != t.tips.size()) throw std::runtime_error("Tree/alignment leaf counts differ");
        for (auto& x : t.tips) {
            auto it = id.find(x.first);
            if (it == id.end()) throw std::runtime_error("Tree/alignment names differ: " + x.first);
            g.leaf[x.second] = it->second;
        }
        auto bounded = [](double x) { return std::max(kMinLength, std::min(kMaxLength, x)); };
        for (size_t v = 1; v < t.nodes.size(); ++v) g.edges.push_back({t.nodes[v].parent, int(v), bounded(t.nodes[v].length)});
        if (t.nodes[0].children.size() == 2) { // a degree-two Newick root is not an edge
            const int x = t.nodes[0].children[0], y = t.nodes[0].children[1];
            double length = 0; std::vector<Edge> kept;
            for (auto e : g.edges) { if (e.u == 0) length += e.length; else kept.push_back(e); }
            kept.push_back({x, y, bounded(length)}); g.edges = std::move(kept);
        }
        std::vector<std::vector<int>> incident(g.leaf.size());
        for (size_t e = 0; e < g.edges.size(); ++e) { incident[g.edges[e].u].push_back(int(e)); incident[g.edges[e].v].push_back(int(e)); }
        const size_t original = g.leaf.size();
        for (size_t v = 0; v < original; ++v) {
            if (g.leaf[v] >= 0 && incident[v].size() != 1) throw std::runtime_error("Leaf label on an internal node");
            while (g.leaf[v] < 0 && incident[v].size() > 3) {
                const int fresh = int(g.leaf.size()); g.leaf.push_back(-1); incident.emplace_back();
                for (int k = 0; k < 2; ++k) {
                    const int e = incident[v].back(); incident[v].pop_back();
                    (g.edges[e].u == int(v) ? g.edges[e].u : g.edges[e].v) = fresh; incident[fresh].push_back(e);
                }
                g.edges.push_back({int(v), fresh, kMinLength});
                incident[v].push_back(int(g.edges.size()) - 1); incident[fresh].push_back(int(g.edges.size()) - 1);
                ++g.resolved_polytomy_edges;
            }
        }
        g.rebuild();
        return g;
    }
    void write(const std::string& path) const {
        std::ofstream out(path); if (!out) throw std::runtime_error("Cannot write tree");
        out << std::setprecision(10);
        std::function<void(int, int)> emit = [&](int v, int parent) {
            if (leaf[v] >= 0) { out << names[leaf[v]]; return; }
            out << '('; bool first = true;
            for (int e : adj[v]) {
                const int w = other(e, v); if (w == parent) continue;
                if (!first) out << ',';
                first = false; emit(w, v); out << ':' << edges[e].length;
            }
            out << ')';
        };
        emit(root, -1); out << ";\n";
        if (!out) throw std::runtime_error("Cannot write tree");
    }
};

// Spectral edge coefficients: site likelihood = sum_j a[j] exp(rate_j t).
struct Coefficients {
    std::vector<double> a, offset, rate;
    const std::vector<double>* weights = nullptr;
    int width = 0;
    // score and fit are compiled once, out of line: a copy inlined into each
    // caller may round a product-and-add differently (fused or not), and the
    // callers must agree bit for bit.
    __attribute__((noinline)) double score(double t, double* first = nullptr, double* second = nullptr) const {
        double ex[K * 24], dx[K * 24], dd[K * 24];
        if (width > K * 24) throw std::logic_error("Coefficient width exceeds the supported state count");
        for (int j = 0; j < width; ++j) { ex[j] = std::exp(rate[j] * t); dx[j] = rate[j] * ex[j]; dd[j] = rate[j] * dx[j]; }
        const long n = long(offset.size()), groups = (n + 3) / 4; const bool derive = first || second;
        value_.resize(n); if (derive) { slope_.resize(n); curve_.resize(n); }
        // Sites are independent. Their terms are added afterwards in site
        // order, so the sum is the same however many threads share the loop.
        // Four sites advance together so that their sums do not wait on
        // each other.
        #pragma omp parallel for schedule(static) if(n >= 1024 && !omp_in_parallel())
        for (long group = 0; group < groups; ++group) {
            const long s0 = group * 4, count = std::min<long>(4, n - s0);
            double v[4] = {0, 0, 0, 0}, v1[4] = {0, 0, 0, 0}, v2[4] = {0, 0, 0, 0};
            const double* x0 = &a[size_t(s0) * width];
#ifdef RABBIT_TREE_ML_AVX2
            if (width % 4 == 0) {
                if (count == 4 && derive) {
                    const double* x1 = x0 + width; const double* x2 = x1 + width; const double* x3 = x2 + width;
                    __m256d p0 = _mm256_setzero_pd(), p1 = p0, p2 = p0, p3 = p0, q0 = p0, q1 = p0, q2 = p0, q3 = p0, r0 = p0, r1 = p0, r2 = p0, r3 = p0;
                    for (int j = 0; j < width; j += 4) {
                        const __m256d e = _mm256_loadu_pd(ex + j), e1 = _mm256_loadu_pd(dx + j), e2 = _mm256_loadu_pd(dd + j);
                        __m256d x = _mm256_loadu_pd(x0 + j);
                        p0 = _mm256_fmadd_pd(x, e, p0); q0 = _mm256_fmadd_pd(x, e1, q0); r0 = _mm256_fmadd_pd(x, e2, r0);
                        x = _mm256_loadu_pd(x1 + j);
                        p1 = _mm256_fmadd_pd(x, e, p1); q1 = _mm256_fmadd_pd(x, e1, q1); r1 = _mm256_fmadd_pd(x, e2, r1);
                        x = _mm256_loadu_pd(x2 + j);
                        p2 = _mm256_fmadd_pd(x, e, p2); q2 = _mm256_fmadd_pd(x, e1, q2); r2 = _mm256_fmadd_pd(x, e2, r2);
                        x = _mm256_loadu_pd(x3 + j);
                        p3 = _mm256_fmadd_pd(x, e, p3); q3 = _mm256_fmadd_pd(x, e1, q3); r3 = _mm256_fmadd_pd(x, e2, r3);
                    }
                    v[0] = fold(p0); v[1] = fold(p1); v[2] = fold(p2); v[3] = fold(p3);
                    v1[0] = fold(q0); v1[1] = fold(q1); v1[2] = fold(q2); v1[3] = fold(q3);
                    v2[0] = fold(r0); v2[1] = fold(r1); v2[2] = fold(r2); v2[3] = fold(r3);
                } else if (count == 4) {
                    const double* x1 = x0 + width; const double* x2 = x1 + width; const double* x3 = x2 + width;
                    __m256d p0 = _mm256_setzero_pd(), p1 = p0, p2 = p0, p3 = p0;
                    for (int j = 0; j < width; j += 4) {
                        const __m256d e = _mm256_loadu_pd(ex + j);
                        p0 = _mm256_fmadd_pd(_mm256_loadu_pd(x0 + j), e, p0); p1 = _mm256_fmadd_pd(_mm256_loadu_pd(x1 + j), e, p1);
                        p2 = _mm256_fmadd_pd(_mm256_loadu_pd(x2 + j), e, p2); p3 = _mm256_fmadd_pd(_mm256_loadu_pd(x3 + j), e, p3);
                    }
                    v[0] = fold(p0); v[1] = fold(p1); v[2] = fold(p2); v[3] = fold(p3);
                } else for (long i = 0; i < count; ++i) {
                    const double* x = x0 + size_t(i) * width;
                    __m256d p = _mm256_setzero_pd(), q = p, r = p;
                    for (int j = 0; j < width; j += 4) {
                        const __m256d y = _mm256_loadu_pd(x + j);
                        p = _mm256_fmadd_pd(y, _mm256_loadu_pd(ex + j), p);
                        if (derive) { q = _mm256_fmadd_pd(y, _mm256_loadu_pd(dx + j), q); r = _mm256_fmadd_pd(y, _mm256_loadu_pd(dd + j), r); }
                    }
                    v[i] = fold(p); v1[i] = fold(q); v2[i] = fold(r);
                }
            } else
#endif
            for (long i = 0; i < count; ++i) {
                // Term j goes to partial sum j mod 4 (a ragged end to the first).
                const double* x = x0 + size_t(i) * width;
                double p[4] = {0, 0, 0, 0}, q[4] = {0, 0, 0, 0}, r[4] = {0, 0, 0, 0};
                const int whole = width - width % 4;
                for (int j = 0; j < whole; j += 4) for (int l = 0; l < 4; ++l) {
                    p[l] += x[j + l] * ex[j + l];
                    if (derive) { q[l] += x[j + l] * dx[j + l]; r[l] += x[j + l] * dd[j + l]; }
                }
                for (int j = whole; j < width; ++j) {
                    p[0] += x[j] * ex[j];
                    if (derive) { q[0] += x[j] * dx[j]; r[0] += x[j] * dd[j]; }
                }
                v[i] = (((0. + p[0]) + p[1]) + p[2]) + p[3];
                v1[i] = (((0. + q[0]) + q[1]) + q[2]) + q[3];
                v2[i] = (((0. + r[0]) + r[1]) + r[2]) + r[3];
            }
            for (long i = 0; i < count; ++i) {
                const long s = s0 + i;
                const double value = std::max(v[i], 1e-300);
                value_[s] = std::log(value) + offset[s];
                if (derive) { const double r = v1[i] / value; slope_[s] = r; curve_[s] = v2[i] / value - r * r; }
            }
        }
        double result = 0, d = 0, d2 = 0;
        for (long s = 0; s < n; ++s) {
            const double w = (*weights)[s];
            result += w * value_[s];
            if (derive) { d += w * slope_[s]; d2 += w * curve_[s]; }
        }
        if (first) *first = d;
        if (second) *second = d2;
        return result;
    }
    // Safeguarded Newton ascent from the current length.
    __attribute__((noinline)) std::pair<double, double> fit(double initial, int steps = 6) const {
        double t = std::max(kMinLength, std::min(kMaxLength, initial)), d, dd;
        double best = score(t, &d, &dd);
        for (int it = 0; it < steps; ++it) {
            double delta = dd < 0 ? -d / dd : std::copysign(std::max(.01, t * .5), d);
            delta = std::max(-t * .8, std::min(std::max(.05, t * 4), delta));
            bool improved = false; double moved = 0;
            for (int back = 0; back < 6; ++back) {
                const double next = std::max(kMinLength, std::min(kMaxLength, t + delta));
                if (next == t) break;
                // On the last step backtracking uses only the value. The
                // derivatives would require two more dot products per site.
                const bool another = it + 1 < steps;
                double nd = 0, ndd = 0;
                const double ll = another ? score(next, &nd, &ndd) : score(next);
                if (ll > best + 1e-9) { moved = std::abs(next - t); t = next; best = ll; d = nd; dd = ndd; improved = true; break; }
                delta *= .5;
            }
            if (!improved || moved < 1e-4 * t + 1e-9) break;
        }
        return {t, best};
    }
private:
    mutable std::vector<double> value_, slope_, curve_; // per-site terms of the last evaluation
};

struct Move { int edge = -1, alternative = 0; double gain = 0, baseline = 0, likelihood = 0, baseline_length = 0; std::array<double, 5> lengths{}; };
struct Neighborhood { int central, u, v; std::array<int, 4> edge, node; std::array<double, 5> lengths; };
inline std::array<int, 4> pairing(int alternative) {
    if (alternative == 0) return {{0, 1, 2, 3}};
    if (alternative == 1) return {{0, 2, 1, 3}};
    if (alternative == 2) return {{0, 3, 2, 1}};
    throw std::runtime_error("Invalid NNI alternative");
}
inline Neighborhood neighborhood(const Graph& g, int e) {
    Neighborhood n; n.central = e; n.u = g.edges[e].u; n.v = g.edges[e].v; int i = 0;
    for (int x : {n.u, n.v}) for (int f : g.adj[x]) if (f != e) {
        if (i == 4) throw std::runtime_error("Invalid NNI neighborhood");
        n.edge[i] = f; n.node[i] = g.other(f, x); n.lengths[i] = g.edges[f].length; ++i;
    }
    if (i != 4) throw std::runtime_error("Invalid NNI neighborhood");
    n.lengths[4] = g.edges[e].length; return n;
}
inline void apply_move(Graph& g, const Move& move) {
    auto n = neighborhood(g, move.edge); auto perm = pairing(move.alternative);
    for (int j = 0; j < 4; ++j) {
        const int i = perm[j], attach = j < 2 ? n.u : n.v; auto& e = g.edges[n.edge[i]];
        if (e.u == n.node[i]) e.v = attach; else e.u = attach;
        e.length = move.lengths[i];
    }
    g.edges[n.central].length = move.lengths[4]; g.rebuild();
}

// What is stored: for every internal edge and each of its two directions, the
// message that has already crossed the edge ("arrived"). The message at a node
// away from one of its edges is the product of the two messages arriving along
// its other edges, so every consumer forms it on the fly in registers instead
// of reading a second stored copy, and never repeats the crossing itself.
//
// Messages are kept across changes of the tree. A stored message depends only
// on the part of the tree behind it, so after a move the engine compares the
// tree with the one it last evaluated and discards exactly the messages that
// have a changed edge behind them. What a request needs is then recomputed in
// dependency order; everything else is reused.
template<int S, int SP>
class Engine {
public:
    static constexpr int W = K * SP;
    // Conditional vectors at a node, or the observed codes of a leaf.
    struct Ref { const float* v = nullptr; const int32_t* e = nullptr; const uint8_t* codes = nullptr; };
    // A message that has crossed its edge: vectors, or rows of a leaf's table.
    struct Src { const float* v = nullptr; const int32_t* e = nullptr; const float* table = nullptr; const uint8_t* codes = nullptr; const uint16_t* pattern = nullptr; size_t distinct = 0; };
    // The message at a node away from one edge: a leaf's codes, or the
    // normalized product of the messages arriving along the other two edges.
    struct Pre {
        const uint8_t* codes = nullptr;
        Src a, b;
        const uint16_t* pattern = nullptr;
        const std::vector<size_t>* first = nullptr;
    };
    struct JointIndex {
        std::vector<uint16_t> sites, by_key;
        std::vector<size_t> first;
    };
    struct Projection {
        std::vector<double> values;
        std::vector<int32_t> scales;
        const uint16_t* pattern = nullptr;
        JointIndex joint;
    };
    struct Vec {
        std::vector<float> v; std::vector<int32_t> e;
        // Every producer overwrites its active rows. Do not clear a dense
        // workspace just because the preceding edge used fewer distinct sites.
        void reserve(size_t sites) {
            if (v.size() < sites * W) v.resize(sites * W);
            if (e.size() < sites * K) e.resize(sites * K);
        }
        Ref ref() const { return {v.data(), e.data(), nullptr}; }
        Src src() const { return {v.data(), e.data(), nullptr, nullptr}; }
    };
    struct JointRows {
        JointIndex index;
        Vec middle;
    };
    struct Local { // thread-private scratch shared by successive NNI and SPR phases
        std::vector<Vec> T = std::vector<Vec>(4);
        Coefficients coef;
        JointRows transported;
        std::array<Projection, 2> projected;
        std::vector<float> matrix, second, table; std::vector<double> dense;
    };

    Graph g;
    Model model;

    Engine(const Patterns& patterns, const Model& m, const Graph& graph)
        : g(graph), model(m), pat_(patterns), P_(patterns.size()), NC_(int(patterns.code_bits.size())) {
        if (m.S != S || patterns.S != S) throw std::invalid_argument("Model/alignment/engine state counts differ");
        // Respect explicit placement and only partition a stable worker team.
        if (omp_get_proc_bind() == omp_proc_bind_false && !omp_get_dynamic() &&
            !std::getenv("OMP_PROC_BIND") && !std::getenv("OMP_PLACES") && !std::getenv("GOMP_CPU_AFFINITY")) {
            const int team = omp_get_max_threads();
            places_ = rabbit_numa::workerPlaces(team, rabbit_numa::discover(team));
        }
        const size_t edges = g.edges.size(), leaves = pat_.states.size();
        pm_.resize(edges * K * S * SP); pm_length_.assign(edges, -1.);
        tip_.assign(leaves * K * NC_ * SP, 0); tip_edge_.assign(leaves, -1);
        slot_.assign(2 * edges, -1); valid_.assign(2 * edges, 0); mark_.assign(2 * edges, 0);
        for (size_t e = 0; e < edges; ++e) if (is_internal(int(e))) slots_ += 2;
        messages_.resize(slots_);
        next_layout_ = leaves + 1;
        for (int id = slots_; id-- > 0;) free_.push_back(id);
    }
    void set_model(const Model& m) { model = m; memo_.clear(); model_dirty_ = true; fresh_ = false; }
    size_t patterns() const { return P_; }
    double stored_gib() const {
        size_t bytes = 0;
        for (const auto& m : messages_) {
            bytes += m.rows * (W * sizeof(float) + K * sizeof(int32_t));
            bytes += m.pattern.capacity() * sizeof(uint16_t) + m.first.capacity() * sizeof(size_t);
        }
        return double(bytes) / 1073741824.;
    }
    void invalidate() { fresh_ = false; }
    void forget_fits() { memo_.clear(); }
    void lengths_changed() { fresh_ = false; }
    bool is_internal(int e) const { return g.leaf[g.edges[e].u] < 0 && g.leaf[g.edges[e].v] < 0; }

    // Log-likelihood of the current tree and model. Only the messages toward
    // the root that a change has discarded are recomputed.
    double likelihood() {
        sync();
        std::vector<int> wanted;
        for (int k = 0; k < 3; ++k) { const int w = kids_[g.root][k]; if (g.leaf[w] < 0) wanted.push_back(entry(pe_[w], w)); }
        fill(wanted);
        const Src a = stored_or_tip(pe_[kids_[g.root][0]], kids_[g.root][0]), b = stored_or_tip(pe_[kids_[g.root][1]], kids_[g.root][1]),
                  c3 = stored_or_tip(pe_[kids_[g.root][2]], kids_[g.root][2]);
        std::vector<double> site(P_);
        const double* pi = model.pi.data();
        #pragma omp parallel for schedule(static)
        for (long s = 0; s < long(P_); ++s) {
            double value[K]; int oe[K], top_e = INT_MIN;
            for (int c = 0; c < K; ++c) {
                const size_t j = size_t(s) * K + c;
                alignas(32) float o[SP];
                const float* z = row(c3, s, c);
                oe[c] = exponent(a, j) + exponent(b, j) + join(row(a, s, c), row(b, s, c), o);
                for (int q = 0; q < SP; ++q) o[q] *= z[q];
                oe[c] += exponent(c3, j);
                double sum = 0;
                for (int q = 0; q < S; ++q) sum += pi[q] * o[q];
                value[c] = sum; top_e = std::max(top_e, oe[c]);
            }
            double total = 0;
            for (int c = 0; c < K; ++c) total += std::ldexp(value[c], std::max(-2000, oe[c] - top_e));
            site[s] = pat_.weights[s] * (std::log(std::max(total / K, 1e-300)) + top_e * kLn2);
        }
        fresh_ = true;
        return std::accumulate(site.begin(), site.end(), 0.);
    }
    // Makes every stored message arriving at one of `nodes` current.
    void prepare(const std::vector<int>& nodes) {
        sync();
        std::vector<int> wanted;
        for (int v : nodes) if (g.leaf[v] < 0)
            for (int e : g.adj[v]) { const int w = g.other(e, v); if (g.leaf[w] < 0) wanted.push_back(entry(e, w)); }
        fill(wanted);
    }
    void prepare_all() {
        sync();
        std::vector<int> wanted;
        for (size_t d = 0; d < slot_.size(); ++d) if (slot_[d] >= 0) wanted.push_back(int(d));
        fill(wanted);
    }
    double compute(bool directions) { const double value = likelihood(); if (directions) prepare_all(); return value; }

    // The message from `from` that has crossed `edge`. Requires prepare().
    Src arrive(int edge, int from) const {
        if (g.leaf[from] < 0 && !valid_[entry(edge, from)]) throw std::logic_error("Message was not prepared");
        return stored_or_tip(edge, from);
    }
    // The message at `from` away from `edge`.
    Pre pre(int edge, int from) const {
        Pre result;
        if (g.leaf[from] >= 0) { result.codes = pat_.states[g.leaf[from]].data(); return result; }
        int k = 0;
        for (int f : g.adj[from]) if (f != edge) (k++ ? result.b : result.a) = arrive(f, g.other(f, from));
        const int d = entry(edge, from);
        if (slot_[d] >= 0 && valid_[d]) {
            const Message& m = messages_[slot_[d]];
            if (!m.pattern.empty()) { result.pattern = m.pattern.data(); result.first = &m.first; }
        }
        return result;
    }
    // The same message as vectors (in `store`) or leaf codes.
    Ref view(int edge, int from, Vec& store) const {
        const Pre x = pre(edge, from);
        if (x.codes) return {nullptr, nullptr, x.codes};
        product(x.a, x.b, store);
        return store.ref();
    }

    // out = P(length) * in, for all sites and categories.
    void transport(const Ref& in, double length, Vec& out, Local& local) const {
        out.reserve(P_); build_matrix(length, local.matrix, local);
        const float* matrix = local.matrix.data();
        if (in.codes) {
            build_table(matrix, local.table);
            const float* table = local.table.data();
            #pragma omp parallel for schedule(static) if(wide())
            for (long s = 0; s < long(P_); ++s) for (int c = 0; c < K; ++c)
                std::memcpy(&out.v[(size_t(s) * K + c) * SP], table + (size_t(c) * NC_ + in.codes[s]) * SP, SP * sizeof(float));
            std::fill(out.e.begin(), out.e.end(), 0);
        } else {
            #pragma omp parallel for schedule(static) if(wide())
            for (long s = 0; s < long(P_); ++s) cross(matrix, in.v + size_t(s) * W, &out.v[size_t(s) * W]);
            std::memcpy(out.e.data(), in.e, P_ * K * sizeof(int32_t));
        }
    }
    // out = P(length) * (message at a node away from an edge).
    void carry(const Pre& x, double length, Vec& out, Local& local) const {
        if (x.codes) { transport(Ref{nullptr, nullptr, x.codes}, length, out, local); return; }
        out.reserve(P_); build_matrix(length, local.matrix, local);
        const float* matrix = local.matrix.data();
        #pragma omp parallel for schedule(static) if(wide())
        for (long s = 0; s < long(P_); ++s) {
            alignas(32) float t[W];
            load(x, s, t, &out.e[size_t(s) * K]);
            cross(matrix, t, &out.v[size_t(s) * W]);
        }
    }
    // Fitting a different length changes the values, but sites that shared
    // one conditional vector still share it. Keep that indexing for the
    // next branch of the same fit.
    Src carry_indexed(const Pre& x, double length, Vec& out, Local& local) const {
        if (x.codes) {
            build_matrix(length, local.matrix, local);
            build_table(local.matrix.data(), out.v);
            return {nullptr, nullptr, out.v.data(), x.codes};
        }
        if (!x.pattern) {
            carry(x, length, out, local);
            return out.src();
        }
        const size_t n = x.first->size();
        out.reserve(n);
        build_matrix(length, local.matrix, local);
        const float* matrix = local.matrix.data();
        #pragma omp parallel for schedule(static) if(wide() && n >= 512)
        for (long j = 0; j < long(n); ++j) {
            alignas(32) float t[W];
            load(x, (*x.first)[j], t, out.e.data() + j*K);
            cross(matrix, t, out.v.data() + j*W);
        }
        return {out.v.data(), out.e.data(), nullptr, nullptr, x.pattern, n};
    }
    void product(const Src& x, const Src& y, Vec& out) const {
        out.reserve(P_);
        #pragma omp parallel for schedule(static) if(wide())
        for (long s = 0; s < long(P_); ++s) for (int c = 0; c < K; ++c) {
            const size_t j = size_t(s) * K + c;
            out.e[j] = exponent(x, j) + exponent(y, j) + join(row(x, s, c), row(y, s, c), &out.v[j * SP]);
        }
    }
    void product(const Vec& x, const Vec& y, Vec& out) const { product(x.src(), y.src(), out); }
    void coefficients(const Ref& x, const Ref& y, Coefficients& out) const {
        shape(out);
        #pragma omp parallel for schedule(static) if(wide())
        for (long s = 0; s < long(P_); ++s) {
            double xt[K * S], yt[K * S];
            int e[K];
            for (int c = 0; c < K; ++c) e[c] = (x.e ? x.e[s * K + c] : 0) + (y.e ? y.e[s * K + c] : 0);
            const Spectrum px = spectral(x.codes, s, x.codes ? nullptr : x.v + size_t(s) * W, xt), py = spectral(y.codes, s, y.codes ? nullptr : y.v + size_t(s) * W, yt);
            combine(px, py, e, s, out);
        }
    }
    // Coefficients of the edge between two such messages, formed site by site.
    void coefficients(const Pre& x, const Pre& y, Local& local) const {
        auto& out = local.coef;
        project(x, local.projected[0]); project(y, local.projected[1]);
        shape(out);
        #pragma omp parallel for schedule(static) if(wide())
        for (long s = 0; s < long(P_); ++s) {
            double xt[K * S], yt[K * S];
            int e[K], ye[K];
            const Spectrum px = projection_at(x, local.projected[0], s, xt, e);
            const Spectrum py = projection_at(y, local.projected[1], s, yt, ye);
            for (int c = 0; c < K; ++c) e[c] += ye[c];
            combine(px, py, e, s, out);
        }
    }
    // Coefficients of the edge behind `x`, whose other end receives `mate`
    // and, across a branch with transition `matrix`, the product of `p` and `q`.
    void coefficients(const Pre& x, const Src& p, const Src& q, const float* matrix, const Src& mate, Local& local) const {
        auto& out = local.coef;
        project(x, local.projected[0]);
        shape(out);
        auto& carried = local.transported;
        const bool indexed = joint_rows(p, q, carried.index);
        if (indexed) transport_rows(p, q, matrix, carried);
        #pragma omp parallel for schedule(static) if(wide())
        for (long s = 0; s < long(P_); ++s) {
            alignas(32) float yv[W], t[W], u[W];
            double xt[K * S], yt[K * S];
            int e[K], ye[K];
            const float* crossed = u;
            if (indexed) {
                const size_t r = carried.index.sites[s];
                crossed = carried.middle.v.data() + r*W;
                std::memcpy(ye, carried.middle.e.data()+r*K, sizeof ye);
            } else {
                for (int c = 0; c < K; ++c) {
                    const size_t j = size_t(s) * K + c;
                    ye[c] = exponent(p, j) + exponent(q, j) + join(row(p, s, c), row(q, s, c), t+c*SP);
                }
                cross(matrix, t, u);
            }
            for (int c = 0; c < K; ++c)
                ye[c] += exponent(mate, size_t(s)*K+c) + join(crossed+c*SP, row(mate, s, c), yv+c*SP);
            const Spectrum px = projection_at(x, local.projected[0], s, xt, e);
            for (int c = 0; c < K; ++c) e[c] += ye[c];
            const Spectrum py = spectral(nullptr, s, yv, yt);
            combine(px, py, e, s, out);
        }
    }

    // Spectral transform of a whole message, reusable across many partners.
    // A leaf already has this form in the observed-code table.
    void project(const Pre& x, Projection& out, bool dense = false) const {
        out.pattern = nullptr;
        if (x.codes) return;
        const std::vector<size_t>* first = x.first;
        if (first) out.pattern = x.pattern;
        else if (joint_rows(x.a, x.b, out.joint)) {
            first = &out.joint.first;
            out.pattern = out.joint.sites.data();
        }
        if (!first && !dense) return;
        const size_t n = first ? first->size() : P_;
        if (out.values.size() < n*K*S) out.values.resize(n*K*S);
        if (out.scales.size() < n*K) out.scales.resize(n*K);
        #pragma omp parallel for schedule(static) if(wide() && n >= 512)
        for (long i = 0; i < long(n); ++i) {
            const size_t site = first ? (*first)[i] : size_t(i);
            alignas(32) float v[W];
            load(x, site, v, out.scales.data()+size_t(i)*K);
            spectral(nullptr, site, v, out.values.data()+size_t(i)*K*S);
        }
    }
    void coefficients(const std::vector<double>& xs, const int32_t* xe, const Ref& y, Coefficients& out) const {
        shape(out);
        #pragma omp parallel for schedule(static) if(wide())
        for (long s = 0; s < long(P_); ++s) {
            double yt[K * S];
            int e[K];
            for (int c = 0; c < K; ++c) e[c] = (xe ? xe[s * K + c] : 0) + (y.e ? y.e[s * K + c] : 0);
            const Spectrum px{&xs[size_t(s) * K * S], S}, py = spectral(y.codes, s, y.codes ? nullptr : y.v + size_t(s) * W, yt);
            combine(px, py, e, s, out);
        }
    }
    // During one SPR scan every target is split at the same midpoint for
    // every prune. Build its transition matrix and tip table once per round.
    struct RepeatedSide {
        const uint16_t* pattern = nullptr; // frozen for the duration of a scan
        Vec midpoint;
    };
    struct Midpoints {
        std::vector<float> matrix, tip;
        std::vector<RepeatedSide> side;
    };
    Midpoints midpoints(const std::vector<char>& active = {}) const {
        Midpoints cache;
        cache.matrix.resize(pm_.size());
        cache.tip.resize(tip_.size());
        #pragma omp parallel for schedule(static) if(g.edges.size() >= 64)
        for (long i = 0; i < long(g.edges.size()); ++i) {
            const Edge& edge = g.edges[i];
            if (!active.empty() && (!active[edge.u] || !active[edge.v])) continue;
            float* matrix = cache.matrix.data() + size_t(i) * K * S * SP;
            double dense[S * S];
            fill_matrix(std::max(kMinLength, edge.length / 2), matrix, dense);
            const int leaf = std::max(g.leaf[edge.u], g.leaf[edge.v]);
            if (leaf >= 0) fill_table(matrix, cache.tip.data() + size_t(leaf) * K * NC_ * SP);
        }
        // The same subtree patterns used by pruning also index the midpoint.
        cache.side.resize(2 * g.edges.size());
        #pragma omp parallel for schedule(dynamic, 4) if(g.edges.size() >= 64)
        for (long d = 0; d < long(slot_.size()); ++d) {
            if (slot_[d] < 0 || !valid_[d]) continue;
            const Message& msg = messages_[slot_[d]];
            if (msg.pattern.empty()) continue;
            const int edge = d/2, from = d%2 ? g.edges[edge].v : g.edges[edge].u;
            if (!active.empty() && (!active[from] || !active[g.other(edge, from)])) continue;
            const Pre x = pre(edge, from);
            auto& side = cache.side[d];
            side.pattern = msg.pattern.data();
            side.midpoint.reserve(msg.first.size());
            const float* matrix = cache.matrix.data() + size_t(edge)*K*S*SP;
            for (size_t r = 0; r < msg.first.size(); ++r) {
                alignas(32) float at_node[W];
                load(x, msg.first[r], at_node, side.midpoint.e.data() + r*K);
                cross(matrix, at_node, side.midpoint.v.data() + r*W);
            }
        }
        return cache;
    }
    // When two incoming messages have small repeat tables, the product and
    // its transport depend only on the two row IDs. Track a joint row ID per
    // site. Each worker reuses its own table for successive candidates.
    bool joint_rows(const Src& x, const Src& y, JointIndex& out) const {
        const size_t a = x.codes ? size_t(NC_) : x.distinct;
        const size_t b = y.codes ? size_t(NC_) : y.distinct;
        const size_t limit = std::min<size_t>(P_ / 2, UINT16_MAX);
        if (!a || !b || !limit || a > UINT16_MAX || b > UINT16_MAX) return false;
        const bool direct = a <= (4 * limit) / b;
        const size_t row_limit = direct ? limit : std::min(limit, P_ / 4);
        if (!direct && std::max(a, b) > row_limit) return false;

        size_t capacity = a * b;
        if (!direct) {
            capacity = 2;
            while (capacity < 2 * row_limit) capacity *= 2;
        }
        out.by_key.assign(capacity, UINT16_MAX);
        out.sites.resize(P_);
        out.first.clear();
        auto code = [](const Src& src, size_t site) -> uint32_t {
            return src.codes ? src.codes[site] : src.pattern[site];
        };
        // For a large Cartesian product store only observed pairs. Resolve a
        // collision against its first site's two actual codes, so the worker
        // needs just one 16-bit slot per entry in either layout.
        auto index = [&](auto hashed) {
            for (size_t s = 0; s < P_; ++s) {
                const uint32_t l = code(x, s), r = code(y, s);
                size_t at = size_t(l) * b + r;
                if constexpr (decltype(hashed)::value) {
                    const uint32_t hash = ((l << 16) | r) * UINT32_C(2654435761);
                    const size_t mask = capacity - 1;
                    at = (hash ^ (hash >> 16)) & mask;
                    while (out.by_key[at] != UINT16_MAX) {
                        const size_t hit = out.first[out.by_key[at]];
                        if (code(x, hit) == l && code(y, hit) == r) break;
                        at = (at + 1) & mask;
                    }
                }
                auto& id = out.by_key[at];
                if (id == UINT16_MAX) {
                    if (out.first.size() == row_limit) return false;
                    id = uint16_t(out.first.size());
                    out.first.push_back(s);
                }
                out.sites[s] = id;
            }
            return true;
        };
        return direct ? index(std::false_type{}) : index(std::true_type{});
    }
    // Transport each distinct product once. During SPR the same product
    // also crosses the original edge to supply the next target on the path.
    void transport_rows(const Src& a, const Src& b, const float* matrix, JointRows& rows,
                        const float* onward_matrix = nullptr, Vec* onward = nullptr) const {
        const size_t n = rows.index.first.size();
        rows.middle.reserve(n);
        if (onward) onward->reserve(n);
        #pragma omp parallel for schedule(static) if(wide() && n >= 512)
        for (long r = 0; r < long(n); ++r) {
            const size_t s = rows.index.first[r];
            alignas(32) float v[W];
            for (int c = 0; c < K; ++c) {
                const size_t j = s*K+c;
                rows.middle.e[r*K+c] = exponent(a, j) + exponent(b, j)
                    + join(row(a, s, c), row(b, s, c), v+c*SP);
            }
            cross(matrix, v, rows.middle.v.data()+r*W);
            if (onward) {
                cross(onward_matrix, v, onward->v.data()+r*W);
                std::memcpy(onward->e.data()+r*K, rows.middle.e.data()+r*K, K*sizeof(int32_t));
            }
        }
    }
    // One trial insertion of a pruned subtree into the middle of an edge.
    // `incoming` and `third` meet at the near end of the edge.
    // `far` is the message at the other end.
    // Fills the pendant-branch coefficients and, with `next`, the message
    // carried across the whole edge. Nothing else leaves the registers.
    Src insertion(const uint8_t* tip_codes, const Projection& subtree, const Src& incoming, const Src& third, const Pre& far,
                   const Midpoints& mid, int edge, int far_node, Coefficients& out, Vec* next, JointRows& scratch) const {
        shape(out);
        const size_t first = size_t(edge) * K * S * SP;
        const float* mh = mid.matrix.data() + first;
        const float* mf = pm_.data() + first;
        const float* table = far.codes ? mid.tip.data() + size_t(g.leaf[far_node]) * K * NC_ * SP : nullptr;
        const RepeatedSide& side = mid.side[entry(edge, far_node)];
        const bool indexed = joint_rows(incoming, third, scratch.index);
        if (indexed) transport_rows(incoming, third, mh, scratch, mf, next);
        else if (next) next->reserve(P_);
        #pragma omp parallel for schedule(static) if(wide())
        for (long base = 0; base < long(P_); base += 2) {
            const size_t count = std::min<size_t>(2, P_ - size_t(base));
            alignas(32) float here[2][W], near[2][W], far_input[2][W], away[2][W];
            int he[2][K], fe[2][K];
            const bool dense_far = !table && !side.pattern;
            for (size_t n = 0; n < count; ++n) {
                const size_t s = base + n, j = s * K;
                if (!indexed) for (int c = 0; c < K; ++c)
                    he[n][c] = exponent(incoming, j+c) + exponent(third, j+c)
                        + join(row(incoming, s, c), row(third, s, c), here[n]+c*SP);
                if (dense_far) load(far, s, far_input[n], fe[n]);
            }
            // A pair of sites shares both transition matrices. The odd tail
            // uses the same state summation order as a full pair.
            if (count == 2) {
                if (!indexed) cross_pair(mh, here[0], here[1], near[0], near[1]);
                if (dense_far) cross_pair(mh, far_input[0], far_input[1], away[0], away[1]);
                if (next && !indexed) cross_pair(mf, here[0], here[1], &next->v[base*W], &next->v[(base+1)*W]);
            } else {
                if (!indexed) cross(mh, here[0], near[0]);
                if (dense_far) cross(mh, far_input[0], away[0]);
                if (next && !indexed) cross(mf, here[0], &next->v[base*W]);
            }
            for (size_t n = 0; n < count; ++n) {
                const size_t s = base + n, j = s * K;
                alignas(32) float joined[W];
                double yt[K*S]; int e[K];
                const size_t r = indexed ? scratch.index.sites[s] : 0;
                const float* near_row = indexed ? scratch.middle.v.data()+r*W : near[n];
                const int* near_exp = indexed ? scratch.middle.e.data()+r*K : he[n];
                const size_t sj = (subtree.pattern ? size_t(subtree.pattern[s]) : s)*K;
                for (int c = 0; c < K; ++c) {
                    const float* other;
                    int scale = 0;
                    if (table) other = table + (size_t(c)*NC_ + far.codes[s])*SP;
                    else if (side.pattern) {
                        const size_t k = size_t(side.pattern[s])*K + c;
                        other = side.midpoint.v.data() + k*SP;
                        scale = side.midpoint.e[k];
                    } else { other = away[n]+c*SP; scale = fe[n][c]; }
                    e[c] = near_exp[c] + scale + join(near_row+c*SP, other, joined+c*SP);
                    if (!tip_codes) e[c] += subtree.scales[sj+c];
                }
                if (next && !indexed) std::memcpy(&next->e[j], he[n], sizeof he[n]);
                const Spectrum px = tip_codes ? Spectrum{&tip_spectral_[size_t(tip_codes[s])*S], 0} : Spectrum{&subtree.values[sj*S], S};
                combine(px, spectral(nullptr, s, joined, yt), e, s, out);
            }
        }
        if (!next) return {};
        if (!indexed) return next->src();
        return {next->v.data(), next->e.data(), nullptr, nullptr, scratch.index.sites.data(), scratch.index.first.size()};
    }

    // Jointly fitted lengths and log-likelihood of one of the three
    // arrangements around an internal edge. passes == 0 fits the central
    // branch only. Requires prepare() of the six nodes of the neighbourhood.
    Move fit_arrangement(const Neighborhood& n, int alternative, int passes, Local& local, double screened_length = -1) const {
        Move out; out.edge = n.central; out.alternative = alternative; out.lengths = n.lengths;
        Src t[4];
        for (int i = 0; i < 4; ++i) t[i] = arrive(n.edge[i], n.node[i]);
        const auto perm = pairing(alternative);
        int mate[4], opposite[4][2];
        for (int j = 0; j < 4; ++j) { const int i = perm[j]; mate[i] = perm[j ^ 1]; opposite[i][0] = perm[j < 2 ? 2 : 0]; opposite[i][1] = perm[j < 2 ? 3 : 1]; }
        auto central = [&] {
            Pre x, y; x.a = t[perm[0]]; x.b = t[perm[1]]; y.a = t[perm[2]]; y.b = t[perm[3]];
            coefficients(x, y, local);
            const auto r = local.coef.fit(out.lengths[4]); out.lengths[4] = r.first; out.likelihood = r.second;
        };
        if (passes && screened_length >= 0) out.lengths[4] = screened_length;
        else central();
        for (int pass = 0; pass < passes; ++pass) {
            build_matrix(out.lengths[4], local.second, local); // the central length is fixed within a pass
            for (int i : {0, 1, 2, 3}) {
                const Pre source = pre(n.edge[i], n.node[i]);
                coefficients(source, t[opposite[i][0]], t[opposite[i][1]], local.second.data(), t[mate[i]], local);
                out.lengths[i] = local.coef.fit(out.lengths[i]).first;
                t[i] = carry_indexed(source, out.lengths[i], local.T[i], local);
            }
            central();
        }
        return out;
    }

    // One Jacobi sweep over all branch lengths, accepted only when the fresh
    // full-tree likelihood improves.
    double branch_pass(double current) {
        if (!fresh_) current = likelihood();
        prepare_all();
        const size_t edges = g.edges.size();
        std::vector<double> proposed(edges);
        locals();
        parallel_fits(long(edges), 4, [&](long e) {
            Local& local = locals_[omp_get_thread_num()];
            coefficients(pre(int(e), g.edges[e].u), pre(int(e), g.edges[e].v), local);
            proposed[e] = local.coef.fit(g.edges[e].length).first;
        });
        const auto before = g.edges;
        for (int back = 0; back < 8; ++back) {
            const double fraction = std::ldexp(1., -back);
            for (size_t e = 0; e < edges; ++e) g.edges[e].length = before[e].length + fraction * (proposed[e] - before[e].length);
            const double ll = likelihood();
            if (ll > current + 1e-6) return ll;
        }
        g.edges = before;
        return likelihood();
    }

    struct Round { double before = 0, after = 0; int screened = 0, fitted = 0, accepted = 0, skipped = 0; std::vector<Move> chosen; };
    // One parallel NNI round. `active` restricts screening to listed edges
    // (empty = all internal edges). `current` must be the likelihood of the
    // tree as it stands.
    Round nni_round(double current, const std::vector<int>& active, int fit_budget, int passes) {
        if (!fresh_) current = likelihood();
        Round round; round.before = round.after = current;
        std::vector<int> internal;
        if (active.empty()) { for (size_t e = 0; e < g.edges.size(); ++e) if (is_internal(int(e))) internal.push_back(int(e)); }
        else for (int e : active) if (is_internal(e)) internal.push_back(e);
        round.screened = int(internal.size());
        if (active.empty()) prepare_all();
        else {
            std::vector<int> nodes;
            for (int e : internal) { const auto n = neighborhood(g, e); nodes.push_back(n.u); nodes.push_back(n.v); nodes.insert(nodes.end(), n.node.begin(), n.node.end()); }
            std::sort(nodes.begin(), nodes.end()); nodes.erase(std::unique(nodes.begin(), nodes.end()), nodes.end());
            prepare(nodes);
        }
        std::vector<Move> ranked(internal.size());
        locals();
        auto screen = [&](long j) {
            Local& local = locals_[omp_get_thread_num()];
            const auto n = neighborhood(g, internal[j]);
            Move result[3];
            for (int alternative = 0; alternative < 3; ++alternative) result[alternative] = fit_arrangement(n, alternative, 0, local);
            const int best = result[1].likelihood >= result[2].likelihood ? 1 : 2;
            ranked[j] = result[best]; ranked[j].baseline = result[0].likelihood;
            ranked[j].baseline_length = result[0].lengths[4];
            ranked[j].gain = result[best].likelihood - result[0].likelihood;
        };
        // With few candidates each fit is spread over the sites instead. That
        // loop is plain: libgomp starts fresh threads for any team opened
        // inside a parallel construct, even one disabled by an if clause.
        if (spread(internal.size())) parallel_fits(long(internal.size()), 1, screen);
        else for (long j = 0; j < long(internal.size()); ++j) screen(j);
        auto by_gain = [](const Move& a, const Move& b) { return a.gain != b.gain ? a.gain > b.gain : a.edge < b.edge; };
        std::sort(ranked.begin(), ranked.end(), by_gain);
        // Skip candidates whose five-branch fit already failed for the same
        // neighbourhood while the screening score has moved by less than half
        // of that deficit (zero-length ties: by less than 0.02).
        if (memo_.size() != g.edges.size()) memo_.assign(g.edges.size(), Memo());
        std::vector<Move> selected; std::vector<double> screened_gain;
        for (const auto& c : ranked) {
            if (int(selected.size()) >= fit_budget || !(c.gain > -2.0)) break;
            const auto n = neighborhood(g, c.edge); const Memo& memo = memo_[c.edge];
            if (memo.valid && memo.node == n.node && memo.alternative == c.alternative && memo.fitted < 1e-3
                && std::abs(memo.screened - c.gain) < std::max(0.02, -0.5 * memo.fitted)) { ++round.skipped; continue; }
            selected.push_back(c); screened_gain.push_back(c.gain);
        }
        ranked.swap(selected); round.fitted = int(ranked.size());
        // The unchanged and the alternative arrangement are separate fits.
        std::vector<Move> fitted(2 * ranked.size());
        auto fit = [&](long j) {
            const Move& c = ranked[j / 2];
            fitted[j] = fit_arrangement(neighborhood(g, c.edge), j % 2 ? c.alternative : 0, passes, locals_[omp_get_thread_num()],
                                        j % 2 ? c.lengths[4] : c.baseline_length);
        };
        if (spread(fitted.size())) parallel_fits(long(fitted.size()), 1, fit);
        else for (long j = 0; j < long(fitted.size()); ++j) fit(j);
        for (size_t j = 0; j < ranked.size(); ++j) {
            const auto n = neighborhood(g, ranked[j].edge);
            Move candidate = fitted[2 * j + 1];
            candidate.baseline = fitted[2 * j].likelihood; candidate.gain = candidate.likelihood - candidate.baseline;
            ranked[j] = candidate;
            Memo& memo = memo_[candidate.edge];
            memo.valid = true; memo.node = n.node; memo.alternative = candidate.alternative;
            memo.screened = screened_gain[j]; memo.fitted = candidate.gain;
        }
        std::sort(ranked.begin(), ranked.end(), by_gain);
        std::vector<char> used(g.leaf.size(), 0); std::vector<Move> chosen;
        for (auto& c : ranked) if (c.gain > 1e-3) {
            const auto n = neighborhood(g, c.edge);
            int touched[6] = {n.u, n.v, n.node[0], n.node[1], n.node[2], n.node[3]};
            bool conflict = false; for (int v : touched) conflict |= used[v] != 0;
            if (conflict) continue;
            chosen.push_back(c); for (int v : touched) used[v] = 1;
        }
        if (chosen.empty()) return round; // nothing applied
        const Graph original = g;
        while (!chosen.empty()) {
            g = original; for (auto& c : chosen) apply_move(g, c);
            const double score = likelihood();
            if (score > current + 1e-3) { round.after = score; round.accepted = int(chosen.size()); round.chosen = chosen; return round; }
            chosen.resize(chosen.size() / 2);
        }
        g = original; round.after = likelihood();
        return round;
    }

    const rabbit_numa::Node* place() const {
        return int(places_.size()) == omp_get_num_threads() ? &places_[omp_get_thread_num()] : nullptr;
    }
    // Scratch of the calling thread; size the pool before a parallel region.
    void locals() const { if (int(locals_.size()) < omp_get_max_threads()) locals_.resize(omp_get_max_threads()); }
    Local& local() const { return locals_[omp_get_thread_num()]; }
    // Each fit makes many passes over the sites. Share sites only for the
    // last few fits, to avoid a team-wide barrier at every Newton step.
    static bool spread(size_t tasks) {
        return tasks >= std::min<size_t>(4, omp_get_max_threads());
    }

private:
    // Keep a worker close to its scratch across scoring rounds. Affinity
    // is scoped to each parallel loop and never inherited by child tools.
    std::vector<rabbit_numa::Node> places_;
    template<class Work>
    void parallel_fits(long count, int chunk, Work work) const {
        #pragma omp parallel
        {
            rabbit_numa::Affinity pin(place());
            #pragma omp for schedule(dynamic, chunk)
            for (long i = 0; i < count; ++i) work(i);
        }
    }

    const Patterns& pat_;
    size_t P_;
    int NC_, slots_ = 0;
    bool model_dirty_ = true, fresh_ = false;
    std::vector<int> order_, pe_, parent_;
    std::vector<std::array<int, 3>> kids_;
    std::vector<Edge> synced_;            // the tree the stored messages were last checked against
    std::vector<int> slot_, free_;        // 2 * edge + (source is v): storage of that message
    std::vector<char> valid_, mark_;
    // Sites with identical observations behind an edge have identical messages.
    // A layout depends on the two ordered child layouts, never on branch length.
    struct Message {
        size_t rows = 0;
        std::unique_ptr<float[]> v;
        std::unique_ptr<int32_t[]> e;
        std::vector<uint16_t> pattern;
        std::vector<size_t> first;  // one original site for each distinct pair
        std::array<uint64_t, 2> children{};
        uint64_t layout = 0;       // zero denotes dense; leaf IDs are 1..N
        int depth = 0;
    };
    std::vector<Message> messages_;
    uint64_t next_layout_ = 0;
    std::vector<uint32_t> pair_keys_;
    std::vector<uint16_t> pair_ids_;

    std::vector<float> pm_, tip_;
    std::vector<double> pm_length_;       // branch length each transition matrix was built for
    std::vector<int> tip_edge_;           // edge each leaf table was built for
    std::vector<double> tip_spectral_;    // code x S
    alignas(64) std::array<double, S*S> spectral_columns_; // [b][k] = W[k][b]
    struct Memo { bool valid = false; std::array<int, 4> node{}; int alternative = 0; double screened = 0, fitted = 0; };
    std::vector<Memo> memo_;
    mutable std::vector<Local> locals_;
    struct Job { int entry; float* v; int32_t* e; const float* matrix; Src a, b; };

    bool wide() const { return P_ >= 512 && !omp_in_parallel(); }
    int entry(int edge, int from) const { return 2 * edge + (g.edges[edge].u == from ? 0 : 1); }
    Src stored(int d) const {
        const auto& m = messages_[slot_[d]];
        return {m.v.get(), m.e.get(), nullptr, nullptr, m.pattern.empty() ? nullptr : m.pattern.data(), m.first.size()};
    }
    void layout(Message& m, const Src& a, const Src& b, const std::array<uint64_t, 2>& children, int depth) {
        if (m.rows && children == m.children) return;
        m.children = children;
        m.layout = 0;
        m.depth = 0;
        m.first.clear();
        // Indirection is useful when it saves at least half of the dense
        // site vectors. Keep indices bounded even on very wide alignments.
        const size_t limit = std::min<size_t>(UINT16_MAX, P_ / 2);
        if (children[0] && children[1] && limit) {
            // Reuse one bounded open-addressing table while discovering layouts.
            size_t capacity = 2;
            while (capacity < 2*limit) capacity *= 2;
            pair_keys_.assign(capacity, UINT32_MAX);
            pair_ids_.resize(capacity);
            m.pattern.resize(P_);
            for (size_t s = 0; s < P_; ++s) {
                const uint32_t l = a.codes ? a.codes[s] : a.pattern[s];
                const uint32_t r = b.codes ? b.codes[s] : b.pattern[s];
                const uint32_t key = (l << 16) | r;
                const uint32_t hash = key * UINT32_C(2654435761);
                size_t j = (hash ^ (hash >> 16)) & (capacity-1);
                while (pair_keys_[j] != UINT32_MAX && pair_keys_[j] != key) j = (j+1) & (capacity-1);
                if (pair_keys_[j] == UINT32_MAX) {
                    if (m.first.size() == limit) { m.first.clear(); break; }
                    pair_keys_[j] = key;
                    pair_ids_[j] = uint16_t(m.first.size());
                    m.first.push_back(s);
                }
                m.pattern[s] = pair_ids_[j];
            }
        }
        if (m.first.empty()) {
            std::vector<uint16_t>().swap(m.pattern);
            std::vector<size_t>().swap(m.first);
        } else {
            m.layout = next_layout_++;
            m.depth = depth;
        }
        const size_t rows = m.layout ? m.first.size() : P_;
        if (m.rows < rows || (m.rows == P_ && m.layout)) {
            m.v.reset(new float[rows * W]);
            m.e.reset(new int32_t[rows * K]);
            m.rows = rows;
        }
    }
    Src stored_or_tip(int edge, int from) const {
        const int leaf = g.leaf[from];
        if (leaf >= 0) return {nullptr, nullptr, &tip_[size_t(leaf) * K * NC_ * SP], pat_.states[leaf].data()};
        return stored(entry(edge, from));
    }
    __attribute__((always_inline)) inline const float* row(const Src& x, size_t s, int c) const {
        return x.table ? x.table + (size_t(c) * NC_ + x.codes[s]) * SP : x.v + ((x.pattern ? x.pattern[s] : s) * K + c) * SP;
    }
    static int exponent(const Src& x, size_t j) {
        return x.e ? x.e[x.pattern ? size_t(x.pattern[j / K])*K + j % K : j] : 0;
    }
    __attribute__((always_inline)) static inline int normalize(float* v) {
        float m = 0;
        for (int a = 0; a < SP; ++a) m = std::max(m, v[a]);
        if (!(m > 0)) return 0;
        uint32_t bits; std::memcpy(&bits, &m, sizeof bits);
        const int e = int((bits >> 23) & 0xff) - 126;
        if (e == 0) return 0;
        const uint32_t inverse = uint32_t(127 - e) << 23; float factor; std::memcpy(&factor, &inverse, sizeof factor);
        for (int a = 0; a < SP; ++a) v[a] *= factor;
        return e;
    }
    // The three kernels below have a register form for 20- and 24-float rows. It
    // performs the same operations on every element in the same order as the
    // plain loops, so both forms give identical bits; what changes is that
    // the running sums stay in registers and several of them advance at once.

    // o = a * b scaled by a power of two; returns the exponent taken out.
    __attribute__((always_inline)) static inline int join(const float* a, const float* b, float* o) {
#ifdef RABBIT_TREE_ML_AVX2
        if constexpr (SP == 24 || SP == 20) {
            using Tail = Lane<SP - 16>;
            __m256 v0 = _mm256_mul_ps(_mm256_loadu_ps(a), _mm256_loadu_ps(b));
            __m256 v1 = _mm256_mul_ps(_mm256_loadu_ps(a + 8), _mm256_loadu_ps(b + 8));
            typename Tail::T v2 = Tail::mul(Tail::load(a + 16), Tail::load(b + 16));
            // Largest element. A NaN is passed over, as std::max does, because
            // the running maximum is the second operand.
            __m128 m4 = Tail::top(v2, _mm256_max_ps(v1, _mm256_max_ps(v0, _mm256_setzero_ps())));
            m4 = _mm_max_ps(_mm_movehl_ps(m4, m4), m4);
            m4 = _mm_max_ss(_mm_shuffle_ps(m4, m4, 1), m4);
            // Keep the scale in SIMD registers. Subtract the exponent
            // bias before broadcasting; a zero row uses unit scale.
            const __m128i bits = _mm_castps_si128(m4);
            const __m128i biased = _mm_and_si128(bits, _mm_set1_epi32(0x7f800000));
            const auto positive = _mm_castps_si128(_mm_cmpgt_ss(m4, _mm_setzero_ps()));
            const auto exponent = _mm_and_si128(positive, _mm_sub_epi32(biased, _mm_set1_epi32(126 << 23)));
            const auto inverse = _mm_sub_epi32(_mm_set1_epi32(127 << 23), exponent);
            const auto factor = _mm256_broadcastss_ps(_mm_castsi128_ps(inverse));
            v0 = _mm256_mul_ps(v0, factor); v1 = _mm256_mul_ps(v1, factor); v2 = Tail::scale(v2, factor);
            _mm256_storeu_ps(o, v0); _mm256_storeu_ps(o + 8, v1); Tail::store(o + 16, v2);
            return _mm_cvtsi128_si32(_mm_srai_epi32(exponent, 23));
        }
#endif
        for (int q = 0; q < SP; ++q) o[q] = a[q] * b[q];
        return normalize(o);
    }
    // The message of a Pre at one site, all categories (untouched for a leaf).
    __attribute__((always_inline)) inline void load(const Pre& x, size_t s, float* v, int* e) const {
        if (x.codes) { for (int c = 0; c < K; ++c) e[c] = 0; return; }
        for (int c = 0; c < K; ++c) {
            const size_t j = s * K + c;
            e[c] = exponent(x.a, j) + exponent(x.b, j) + join(row(x.a, s, c), row(x.b, s, c), v + c * SP);
        }
    }
    // matrix is column-major: matrix[b*SP + a] = P(a -> b).
    __attribute__((always_inline)) static inline void matvec(const float* matrix, const float* x, float* y) {
        float acc[SP];
        for (int a = 0; a < SP; ++a) acc[a] = 0;
        for (int b = 0; b < S; ++b) {
            const float xb = x[b]; const float* column = matrix + size_t(b) * SP;
            for (int a = 0; a < SP; ++a) acc[a] += xb * column[a];
        }
        for (int a = 0; a < SP; ++a) y[a] = acc[a];
    }
    // y = P x for every category of one site (x and y: K rows of SP).
    __attribute__((always_inline)) static inline void cross(const float* matrix, const float* x, float* y) {
#ifdef RABBIT_TREE_ML_AVX2
        if constexpr ((SP == 24 || SP == 20) && K == 4) {
            using Tail = Lane<SP - 16>; using T = typename Tail::T;
            const float* m0 = matrix; const float* m1 = m0 + S * SP; const float* m2 = m1 + S * SP; const float* m3 = m2 + S * SP;
            __m256 a00 = _mm256_setzero_ps(), a01 = a00, a10 = a00, a11 = a00, a20 = a00, a21 = a00, a30 = a00, a31 = a00;
            T a02 = Tail::zero(), a12 = a02, a22 = a02, a32 = a02;
            for (int b = 0; b < S; ++b, m0 += SP, m1 += SP, m2 += SP, m3 += SP) {
                const __m256 x0 = _mm256_broadcast_ss(x + b);
                a00 = _mm256_fmadd_ps(x0, _mm256_loadu_ps(m0), a00); a01 = _mm256_fmadd_ps(x0, _mm256_loadu_ps(m0 + 8), a01); a02 = Tail::fmadd(x0, Tail::load(m0 + 16), a02);
                const __m256 x1 = _mm256_broadcast_ss(x + SP + b);
                a10 = _mm256_fmadd_ps(x1, _mm256_loadu_ps(m1), a10); a11 = _mm256_fmadd_ps(x1, _mm256_loadu_ps(m1 + 8), a11); a12 = Tail::fmadd(x1, Tail::load(m1 + 16), a12);
                const __m256 x2 = _mm256_broadcast_ss(x + 2 * SP + b);
                a20 = _mm256_fmadd_ps(x2, _mm256_loadu_ps(m2), a20); a21 = _mm256_fmadd_ps(x2, _mm256_loadu_ps(m2 + 8), a21); a22 = Tail::fmadd(x2, Tail::load(m2 + 16), a22);
                const __m256 x3 = _mm256_broadcast_ss(x + 3 * SP + b);
                a30 = _mm256_fmadd_ps(x3, _mm256_loadu_ps(m3), a30); a31 = _mm256_fmadd_ps(x3, _mm256_loadu_ps(m3 + 8), a31); a32 = Tail::fmadd(x3, Tail::load(m3 + 16), a32);
            }
            _mm256_storeu_ps(y, a00); _mm256_storeu_ps(y + 8, a01); Tail::store(y + 16, a02); y += SP;
            _mm256_storeu_ps(y, a10); _mm256_storeu_ps(y + 8, a11); Tail::store(y + 16, a12); y += SP;
            _mm256_storeu_ps(y, a20); _mm256_storeu_ps(y + 8, a21); Tail::store(y + 16, a22); y += SP;
            _mm256_storeu_ps(y, a30); _mm256_storeu_ps(y + 8, a31); Tail::store(y + 16, a32);
            return;
        }
#endif
        for (int c = 0; c < K; ++c) matvec(matrix + size_t(c) * S * SP, x + c * SP, y + c * SP);
    }
    // Two vectors, one matrix. Categories are taken two at a time so the
    // register set stays the same as cross(); each vector still accumulates
    // states 0..S-1 and matches cross() bit for bit.
    __attribute__((always_inline)) static void cross_pair(const float* matrix, const float* x0, const float* x1, float* y0, float* y1) {
#ifdef RABBIT_TREE_ML_AVX2
        if constexpr ((SP == 24 || SP == 20) && K == 4) {
            using Tail = Lane<SP - 16>;
            for (int c = 0; c < K; c += 2) {
                const float* m0 = matrix + size_t(c) * S * SP; const float* m1 = m0 + S * SP;
                const float* p0 = x0 + c * SP; const float* p1 = p0 + SP;
                const float* q0 = x1 + c * SP; const float* q1 = q0 + SP;
                __m256 a00 = _mm256_setzero_ps(), a01 = a00, a10 = a00, a11 = a00;
                __m256 b00 = a00, b01 = a00, b10 = a00, b11 = a00;
                typename Tail::T a02 = Tail::zero(), a12 = a02, b02 = a02, b12 = a02;
                for (int s = 0; s < S; ++s, m0 += SP, m1 += SP) {
                    const __m256 u0 = _mm256_loadu_ps(m0), u1 = _mm256_loadu_ps(m0 + 8);
                    const __m256 v0 = _mm256_loadu_ps(m1), v1 = _mm256_loadu_ps(m1 + 8);
                    const typename Tail::T ut = Tail::load(m0 + 16), vt = Tail::load(m1 + 16);
                    const __m256 xp0 = _mm256_broadcast_ss(p0 + s), xp1 = _mm256_broadcast_ss(p1 + s);
                    const __m256 xq0 = _mm256_broadcast_ss(q0 + s), xq1 = _mm256_broadcast_ss(q1 + s);
                    a00 = _mm256_fmadd_ps(xp0, u0, a00); a01 = _mm256_fmadd_ps(xp0, u1, a01); a02 = Tail::fmadd(xp0, ut, a02);
                    a10 = _mm256_fmadd_ps(xp1, v0, a10); a11 = _mm256_fmadd_ps(xp1, v1, a11); a12 = Tail::fmadd(xp1, vt, a12);
                    b00 = _mm256_fmadd_ps(xq0, u0, b00); b01 = _mm256_fmadd_ps(xq0, u1, b01); b02 = Tail::fmadd(xq0, ut, b02);
                    b10 = _mm256_fmadd_ps(xq1, v0, b10); b11 = _mm256_fmadd_ps(xq1, v1, b11); b12 = Tail::fmadd(xq1, vt, b12);
                }
                float* o0 = y0 + c * SP; float* o1 = y1 + c * SP;
                _mm256_storeu_ps(o0, a00); _mm256_storeu_ps(o0 + 8, a01); Tail::store(o0 + 16, a02);
                _mm256_storeu_ps(o0 + SP, a10); _mm256_storeu_ps(o0 + SP + 8, a11); Tail::store(o0 + SP + 16, a12);
                _mm256_storeu_ps(o1, b00); _mm256_storeu_ps(o1 + 8, b01); Tail::store(o1 + 16, b02);
                _mm256_storeu_ps(o1 + SP, b10); _mm256_storeu_ps(o1 + SP + 8, b11); Tail::store(o1 + SP + 16, b12);
            }
            return;
        }
#endif
        cross(matrix, x0, y0); cross(matrix, x1, y1);
    }
    void fill_matrix(double length, float* target, double* dense) const {
        for (int c = 0; c < K; ++c) {
            model.transition(length, model.rates[c], dense);
            float* m = target + size_t(c) * S * SP;
            for (int b = 0; b < S; ++b) {
                for (int a = 0; a < S; ++a) m[size_t(b) * SP + a] = float(dense[a * S + b]);
                for (int a = S; a < SP; ++a) m[size_t(b) * SP + a] = 0;
            }
        }
    }
    void build_matrix(double length, std::vector<float>& matrix, Local& local) const {
        matrix.resize(size_t(K) * S * SP); local.dense.resize(size_t(S) * S);
        fill_matrix(length, matrix.data(), local.dense.data());
    }
    // Rows of P for every observed code: the message of a leaf across its edge.
    void fill_table(const float* matrix, float* table) const {
        std::fill(table, table + size_t(K) * NC_ * SP, 0.f);
        for (int c = 0; c < K; ++c) for (int code = 0; code < NC_; ++code) {
            float* row = table + (size_t(c) * NC_ + code) * SP;
            for (int b = 0; b < S; ++b) if (pat_.code_bits[code] >> b & 1) {
                const float* column = matrix + (size_t(c) * S + b) * SP;
                for (int a = 0; a < SP; ++a) row[a] += column[a];
            }
        }
    }
    void build_table(const float* matrix, std::vector<float>& table) const {
        if (table.size() < size_t(K) * NC_ * SP) table.resize(size_t(K) * NC_ * SP);
        fill_table(matrix, table.data());
    }
    void shape(Coefficients& out) const {
        const int width = K * S;
        out.width = width; out.weights = &pat_.weights; out.a.resize(P_ * width); out.offset.resize(P_);
        out.rate.resize(width);
        for (int c = 0; c < K; ++c) for (int k = 0; k < S; ++k) out.rate[c * S + k] = model.rates[c] * model.lambda[k];
    }
    __attribute__((always_inline)) inline void spectral_of(const float* v, double* buffer) const {
        for (int k = 0; k < S; ++k) buffer[k] = 0;
        // Accumulate over states with unit stride in the spectral index.
        for (int b = 0; b < S; ++b) {
            const double vb = v[b]; const double* column = &spectral_columns_[size_t(b) * S];
            for (int k = 0; k < S; ++k) buffer[k] += vb * column[k];
        }
    }
    // Spectral form of one site: K rows of S, or one shared row for a leaf.
    struct Spectrum { const double* base; size_t stride; const double* at(int c) const { return base + c * stride; } };
    __attribute__((always_inline)) inline Spectrum spectral(const uint8_t* codes, size_t s, const float* v, double* buffer) const {
        if (codes) return {&tip_spectral_[size_t(codes[s]) * S], 0};
#ifdef RABBIT_TREE_ML_AVX2
        if constexpr (S == 20 && K == 4) {
            // Two categories at a time: ten running sums in registers.
            // States are applied in order 0..S-1, matching the scalar sum.
            for (int c = 0; c < K; c += 2) {
                const float* v0 = v + c * SP; const float* v1 = v0 + SP; const double* column = spectral_columns_.data();
                __m256d a0 = _mm256_setzero_pd(), a1 = a0, a2 = a0, a3 = a0, a4 = a0, b0 = a0, b1 = a0, b2 = a0, b3 = a0, b4 = a0;
                for (int b = 0; b < S; ++b, column += S) {
                    const __m256d x0 = _mm256_set1_pd(double(v0[b])), x1 = _mm256_set1_pd(double(v1[b]));
                    const __m256d c0 = _mm256_loadu_pd(column), c1 = _mm256_loadu_pd(column + 4), c2 = _mm256_loadu_pd(column + 8),
                                  c3 = _mm256_loadu_pd(column + 12), c4 = _mm256_loadu_pd(column + 16);
                    a0 = _mm256_fmadd_pd(x0, c0, a0); a1 = _mm256_fmadd_pd(x0, c1, a1); a2 = _mm256_fmadd_pd(x0, c2, a2);
                    a3 = _mm256_fmadd_pd(x0, c3, a3); a4 = _mm256_fmadd_pd(x0, c4, a4);
                    b0 = _mm256_fmadd_pd(x1, c0, b0); b1 = _mm256_fmadd_pd(x1, c1, b1); b2 = _mm256_fmadd_pd(x1, c2, b2);
                    b3 = _mm256_fmadd_pd(x1, c3, b3); b4 = _mm256_fmadd_pd(x1, c4, b4);
                }
                double* o = buffer + c * S;
                _mm256_storeu_pd(o, a0); _mm256_storeu_pd(o + 4, a1); _mm256_storeu_pd(o + 8, a2); _mm256_storeu_pd(o + 12, a3); _mm256_storeu_pd(o + 16, a4);
                _mm256_storeu_pd(o + 20, b0); _mm256_storeu_pd(o + 24, b1); _mm256_storeu_pd(o + 28, b2); _mm256_storeu_pd(o + 32, b3); _mm256_storeu_pd(o + 36, b4);
            }
            return {buffer, size_t(S)};
        }
#endif
        for (int c = 0; c < K; ++c) spectral_of(v + c * SP, buffer + c * S);
        return {buffer, size_t(S)};
    }
    Spectrum projection_at(const Pre& x, const Projection& cached, size_t s, double* values, int* scales) const {
        if (cached.pattern) {
            const size_t row = size_t(cached.pattern[s])*K;
            std::memcpy(scales, cached.scales.data()+row, K*sizeof(*scales));
            return {cached.values.data()+row*S, S};
        }
        alignas(32) float v[W];
        load(x, s, v, scales);
        return spectral(x.codes, s, v, values);
    }
    // Coefficients of one site from the spectral forms of the two messages
    // and their summed exponents.
    __attribute__((always_inline)) inline void combine(const Spectrum& x, const Spectrum& y, const int* e, size_t s, Coefficients& out) const {
        int top = INT_MIN;
        for (int c = 0; c < K; ++c) top = std::max(top, e[c]);
        out.offset[s] = top * kLn2;
        for (int c = 0; c < K; ++c) {
            const double* px = x.at(c); const double* py = y.at(c);
            // With four categories, 2^(-2-gap) is normal through gap 1020.
            // Use exact powers of two there; retain ldexp for the underflow tail.
            static constexpr auto normal_scales = [] {
                std::array<double, 1021> values{};
                values[0] = 1. / K;
                for (size_t i = 1; i < values.size(); ++i) values[i] = .5 * values[i-1];
                return values;
            }();
            const unsigned gap = unsigned(top - e[c]);
            const double factor = gap < normal_scales.size() ? normal_scales[gap]
                : std::ldexp(1. / K, std::max(-2000, e[c] - top));
            double* a = &out.a[(s * K + c) * S];
            for (int k = 0; k < S; ++k) a[k] = px[k] * py[k] * factor;
        }
    }

    // Brings orientation, storage, validity and transition matrices in line
    // with the current tree and model.
    void sync() {
        const size_t nodes = g.leaf.size(), edges = g.edges.size();
        bool topology = synced_.empty(), everything = synced_.empty() || model_dirty_;
        std::vector<int> touched;
        if (!synced_.empty()) for (size_t e = 0; e < edges; ++e) {
            const Edge& was = synced_[e]; const Edge& now = g.edges[e];
            if (was.u != now.u || was.v != now.v) { topology = true; for (int v : {was.u, was.v, now.u, now.v}) touched.push_back(v); }
            else if (was.length != now.length) { touched.push_back(now.u); touched.push_back(now.v); }
        }
        if (topology) {
            order_.assign(1, g.root); pe_.assign(nodes, -1); parent_.assign(nodes, -1); kids_.assign(nodes, {{-1, -1, -1}});
            for (size_t i = 0; i < order_.size(); ++i) {
                const int v = order_[i]; int k = 0;
                for (int e : g.adj[v]) { const int w = g.other(e, v); if (w == parent_[v]) continue; parent_[w] = v; pe_[w] = e; kids_[v][k++] = w; order_.push_back(w); }
            }
            size_t attached = 0; // a suppressed degree-two Newick root stays as an unused node id
            for (size_t v = 0; v < nodes; ++v) attached += !g.adj[v].empty();
            if (order_.size() != attached) throw std::runtime_error("Disconnected tree");
            // Storage follows the internal edges: release it where an edge now ends in a leaf.
            for (size_t e = 0; e < edges; ++e) if (!is_internal(int(e))) for (int k = 0; k < 2; ++k)
                if (slot_[2 * e + k] >= 0) { free_.push_back(slot_[2 * e + k]); slot_[2 * e + k] = -1; valid_[2 * e + k] = 0; }
            for (size_t e = 0; e < edges; ++e) if (is_internal(int(e))) for (int k = 0; k < 2; ++k)
                if (slot_[2 * e + k] < 0) {
                    if (free_.empty()) throw std::logic_error("Message storage exhausted");
                    slot_[2 * e + k] = free_.back(); free_.pop_back(); valid_[2 * e + k] = 0;
                }
        }
        if (everything) std::fill(valid_.begin(), valid_.end(), 0);
        else if (!touched.empty()) {
            // A message is stale when a touched node lies behind it.
            std::vector<int> behind(nodes, 0);
            for (int v : touched) ++behind[v];
            for (size_t i = order_.size(); i-- > 1;) behind[parent_[order_[i]]] += behind[order_[i]];
            const int total = behind[g.root];
            for (size_t i = 1; i < order_.size(); ++i) {
                const int v = order_[i], e = pe_[v];
                if (behind[v]) valid_[entry(e, v)] = 0;
                if (total - behind[v]) valid_[entry(e, parent_[v])] = 0;
            }
        }
        if (model_dirty_) {
            tip_spectral_.assign(size_t(NC_) * S, 0);
            for (int b = 0; b < S; ++b) for (int k = 0; k < S; ++k) spectral_columns_[size_t(b) * S + k] = model.W[size_t(k) * S + b];
            for (int code = 0; code < NC_; ++code) for (int b = 0; b < S; ++b) if (pat_.code_bits[code] >> b & 1)
                for (int k = 0; k < S; ++k) tip_spectral_[size_t(code) * S + k] += model.W[size_t(k) * S + b];
        }
        std::vector<int> stale;
        for (size_t e = 0; e < edges; ++e) {
            const int tip = g.leaf[g.edges[e].u] >= 0 ? g.edges[e].u : g.leaf[g.edges[e].v] >= 0 ? g.edges[e].v : -1;
            if (model_dirty_ || pm_length_[e] != g.edges[e].length || (tip >= 0 && tip_edge_[g.leaf[tip]] != int(e))) stale.push_back(int(e));
        }
        #pragma omp parallel if(stale.size() > 64)
        {
            std::vector<double> dense(static_cast<size_t>(S) * S);
            #pragma omp for schedule(static)
            for (long i = 0; i < long(stale.size()); ++i) {
                const int e = stale[i];
                float* matrix = &pm_[size_t(e) * K * S * SP];
                fill_matrix(g.edges[e].length, matrix, dense.data());
                pm_length_[e] = g.edges[e].length;
                const int tip = g.leaf[g.edges[e].u] >= 0 ? g.edges[e].u : g.leaf[g.edges[e].v] >= 0 ? g.edges[e].v : -1;
                if (tip < 0) continue;
                fill_table(matrix, &tip_[size_t(g.leaf[tip]) * K * NC_ * SP]);
                tip_edge_[g.leaf[tip]] = e;
            }
        }
        synced_ = g.edges; model_dirty_ = false;
    }

    // Recomputes the listed messages and whatever stale messages they are
    // built from, children first. Small repeated-site tables are completed
    // by depth, then each thread walks the dense jobs for its block of sites.
    void fill(const std::vector<int>& wanted) {
        std::vector<Job> jobs; std::vector<int> stack;
        std::vector<std::vector<Job>> compressed;
        auto inputs = [&](int d, int out[2]) {
            const int e = d / 2, from = d % 2 ? g.edges[e].v : g.edges[e].u; int k = 0;
            for (int f : g.adj[from]) if (f != e) { const int far = g.other(f, from); out[k++] = g.leaf[far] < 0 ? entry(f, far) : -1; }
            return from;
        };
        for (int d : wanted) {
            if (valid_[d] || mark_[d]) continue;
            stack.push_back(d);
            while (!stack.empty()) {
                const int top = stack.back(); int need[2];
                if (mark_[top] == 2) { stack.pop_back(); continue; }
                const int from = inputs(top, need);
                if (mark_[top] == 0) {
                    mark_[top] = 1;
                    bool waiting = false;
                    for (int k = 0; k < 2; ++k) if (need[k] >= 0 && !valid_[need[k]] && !mark_[need[k]]) { stack.push_back(need[k]); waiting = true; }
                    if (waiting) continue;
                }
                stack.pop_back(); mark_[top] = 2;
                const int e = top / 2; Job job; job.entry = top; int k = 0;
                std::array<uint64_t, 2> children;
                int depth = 1;
                for (int f : g.adj[from]) if (f != e) {
                    const int far = g.other(f, from), leaf = g.leaf[far];
                    (k ? job.b : job.a) = stored_or_tip(f, far);
                    if (leaf >= 0) children[k] = uint64_t(leaf) + 1;
                    else {
                        const auto& child = messages_[slot_[need[k]]];
                        children[k] = child.layout;
                        depth = std::max(depth, child.depth + 1);
                    }
                    ++k;
                }
                auto& output = messages_[slot_[top]];
                layout(output, job.a, job.b, children, depth);
                job.v = output.v.get(); job.e = output.e.get(); job.matrix = &pm_[size_t(e) * K * S * SP];
                if (output.pattern.empty()) jobs.push_back(job);
                else {
                    if (compressed.size() < size_t(depth)) compressed.resize(depth);
                    compressed[depth-1].push_back(job);
                }
            }
        }
        // Repeated rows may refer to a site in another worker's block.
        // Finish these small tables by subtree depth, then evaluate all dense
        // directions with the usual cache-blocked traversal.
        for (const auto& level : compressed) {
            #pragma omp parallel for schedule(dynamic, 1) if(level.size() >= 4)
            for (long i = 0; i < long(level.size()); ++i) {
                const Job& job = level[i];
                const auto& first = messages_[slot_[job.entry]].first;
                const Pre x{nullptr, job.a, job.b};
                for (size_t r = 0; r < first.size(); ++r) {
                    alignas(32) float v[W];
                    load(x, first[r], v, job.e + r*K);
                    cross(job.matrix, v, job.v + r*W);
                }
            }
            for (const Job& job : level) { valid_[job.entry] = 1; mark_[job.entry] = 0; }
        }
        if (jobs.empty()) return;
        const size_t threads = size_t(omp_get_max_threads());
        // Give each worker one continuous range of site pairs. Revisiting
        // every edge after only a few sites churns the TLB on large trees.
        const size_t block = 2 * std::max<size_t>(1, (P_ + 2 * threads - 1) / (2 * threads));
        const long blocks = long((P_ + block - 1) / block);
        #pragma omp parallel for schedule(static)
        for (long blk = 0; blk < blocks; ++blk) {
            rabbit_numa::Affinity pin(place());
            const size_t s0 = size_t(blk) * block, s1 = std::min(P_, s0 + block);
            for (const Job& job : jobs) {
                size_t s = s0;
                for (; s + 1 < s1; s += 2) {
                    alignas(32) float t0[W], t1[W];
                    for (int c = 0; c < K; ++c) {
                        const size_t j0 = s * K + c, j1 = (s + 1) * K + c;
                        job.e[j0] = exponent(job.a, j0) + exponent(job.b, j0) + join(row(job.a, s, c), row(job.b, s, c), t0 + c * SP);
                        job.e[j1] = exponent(job.a, j1) + exponent(job.b, j1) + join(row(job.a, s + 1, c), row(job.b, s + 1, c), t1 + c * SP);
                    }
                    cross_pair(job.matrix, t0, t1, job.v + s * W, job.v + (s + 1) * W);
                }
                if (s < s1) {
                    alignas(32) float t[W];
                    for (int c = 0; c < K; ++c) {
                        const size_t j = s * K + c;
                        job.e[j] = exponent(job.a, j) + exponent(job.b, j) + join(row(job.a, s, c), row(job.b, s, c), t + c * SP);
                    }
                    cross(job.matrix, t, job.v + s * W);
                }
            }
        }
        for (const Job& job : jobs) { valid_[job.entry] = 1; mark_[job.entry] = 0; }
    }
};

}} // namespace rabbit_tree::ml
