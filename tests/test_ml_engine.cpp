// Correctness checks for the native DNA/protein likelihood engine. They use
// ancestral-state enumeration, the independently tested dna_site_tree.h and
// simulated data only; no external tree-building tool is involved.
#include "ml_search.h"
#include "dna_site_tree.h"
#include <iostream>
#include <random>

using namespace rabbit_tree;
using namespace rabbit_tree::ml;

static int failures = 0;
#define CHECK(condition, message) do { if (!(condition)) { ++failures; std::cerr << "FAIL: " << message << " (line " << __LINE__ << ")\n"; } } while (0)

static void write_text(const std::string& path, const std::string& text) { std::ofstream out(path); out << text; }

static void check_model(const Model& m, const char* label) {
    const int S = m.S; std::vector<double> p(S * S), q(S * S), r(S * S);
    for (double t : {1e-6, 0.03, 0.7, 4.0}) {
        m.transition(t, 1, p.data());
        for (int a = 0; a < S; ++a) {
            double sum = 0; for (int b = 0; b < S; ++b) { sum += p[a*S+b]; CHECK(p[a*S+b] >= 0, label); }
            CHECK(std::abs(sum - 1) < 1e-10, std::string(label) + " row sum");
            for (int b = 0; b < S; ++b) CHECK(std::abs(m.pi[a] * p[a*S+b] - m.pi[b] * p[b*S+a]) < 1e-12, std::string(label) + " reversibility");
        }
    }
    m.transition(.2, 1, p.data()); m.transition(.5, 1, q.data()); m.transition(.7, 1, r.data());
    for (int a = 0; a < S; ++a) for (int b = 0; b < S; ++b) {
        double sum = 0; for (int k = 0; k < S; ++k) sum += p[a*S+k] * q[k*S+b];
        CHECK(std::abs(sum - r[a*S+b]) < 1e-10, std::string(label) + " Chapman-Kolmogorov");
    }
    // Unit mean rate: -sum pi_a Q_aa = 1, from a small-t finite difference.
    const double h = 1e-5; m.transition(h, 1, p.data()); double rate = 0;
    for (int a = 0; a < S; ++a) rate += m.pi[a] * (1 - p[a*S+a]) / h;
    CHECK(std::abs(rate - 1) < 1e-3, std::string(label) + " normalization");
}

// Random unrooted binary tree as Newick, and sequences simulated along it.
struct Simulated { std::string newick; std::vector<std::string> names, sequences; };
static Simulated simulate(const Model& m, int taxa, int sites, unsigned seed, const char* alphabet, double missing) {
    std::mt19937 rng(seed); std::uniform_real_distribution<double> unit(0, 1);
    struct Node { int left = -1, right = -1; double length = 0; std::string name; };
    std::vector<Node> nodes(taxa); std::vector<int> active(taxa);
    for (int i = 0; i < taxa; ++i) { nodes[i].name = "t" + std::to_string(i); active[i] = i; }
    auto length = [&] { return 0.02 + 0.25 * unit(rng) * unit(rng); };
    while (active.size() > 1) {
        std::shuffle(active.begin(), active.end(), rng);
        const int a = active.back(); active.pop_back(); const int b = active.back(); active.pop_back();
        nodes[a].length = length(); nodes[b].length = length();
        Node parent; parent.left = a; parent.right = b; nodes.push_back(parent); active.push_back(int(nodes.size()) - 1);
    }
    const int S = m.S, root = active[0];
    std::vector<std::vector<int>> state(nodes.size(), std::vector<int>(sites));
    std::vector<int> category(sites);
    std::vector<double> p(S * S);
    auto draw = [&](const double* row) { double x = unit(rng), sum = 0; for (int b = 0; b < S; ++b) { sum += row[b]; if (x < sum) return b; } return S - 1; };
    for (int s = 0; s < sites; ++s) { category[s] = int(unit(rng) * K) % K; state[root][s] = draw(m.pi.data()); }
    std::function<void(int)> descend = [&](int v) {
        for (int child : {nodes[v].left, nodes[v].right}) if (child >= 0) {
            for (int c = 0; c < K; ++c) {
                m.transition(nodes[child].length, m.rates[c], p.data());
                for (int s = 0; s < sites; ++s) if (category[s] == c) state[child][s] = draw(&p[state[v][s] * S]);
            }
            descend(child);
        }
    };
    descend(root);
    std::function<std::string(int)> text = [&](int v) {
        if (nodes[v].left < 0) return nodes[v].name;
        std::ostringstream out; out << std::setprecision(10) << '(' << text(nodes[v].left) << ':' << nodes[nodes[v].left].length << ','
            << text(nodes[v].right) << ':' << nodes[nodes[v].right].length << ')';
        return out.str();
    };
    Simulated result; result.newick = text(root) + ";\n";
    for (int i = 0; i < taxa; ++i) {
        std::string row(sites, '-');
        for (int s = 0; s < sites; ++s) if (unit(rng) >= missing) row[s] = alphabet[state[i][s]];
        result.names.push_back(nodes[i].name); result.sequences.push_back(row);
    }
    return result;
}
static std::string fasta(const Simulated& data) {
    std::string out; for (size_t i = 0; i < data.names.size(); ++i) out += ">" + data.names[i] + "\n" + data.sequences[i] + "\n"; return out;
}
static std::set<std::set<std::string>> splits(const Graph& g) {
    std::set<std::set<std::string>> result; std::set<std::string> all(g.names.begin(), g.names.end());
    for (size_t e = 0; e < g.edges.size(); ++e) {
        std::set<std::string> side; std::vector<int> stack{g.edges[e].v}; std::vector<char> seen(g.leaf.size(), 0);
        seen[g.edges[e].u] = seen[g.edges[e].v] = 1;
        while (!stack.empty()) {
            const int v = stack.back(); stack.pop_back();
            if (g.leaf[v] >= 0) side.insert(g.names[g.leaf[v]]);
            for (int f : g.adj[v]) { const int w = g.other(f, v); if (!seen[w]) { seen[w] = 1; stack.push_back(w); } }
        }
        if (side.size() < 2 || side.size() + 2 > all.size()) continue;
        if (!side.count(*all.begin())) { std::set<std::string> flipped; for (auto& x : all) if (!side.count(x)) flipped.insert(x); side = flipped; }
        result.insert(side);
    }
    return result;
}

// Direct enumeration of all internal states for a five-leaf tree.
template<int S, int SP>
static double enumerate(const Engine<S, SP>& engine, const Patterns& p) {
    const Graph& g = engine.g; const Model& m = engine.model;
    std::vector<int> internal; for (size_t v = 0; v < g.leaf.size(); ++v) if (g.leaf[v] < 0 && !g.adj[v].empty()) internal.push_back(int(v));
    std::vector<std::vector<double>> matrix(g.edges.size() * K, std::vector<double>(S * S));
    for (size_t e = 0; e < g.edges.size(); ++e) for (int c = 0; c < K; ++c) m.transition(g.edges[e].length, m.rates[c], matrix[e * K + c].data());
    double total = 0; std::vector<int> assigned(g.leaf.size(), 0);
    long combos = 1; for (size_t i = 0; i < internal.size(); ++i) combos *= S;
    for (size_t s = 0; s < p.size(); ++s) {
        double site = 0;
        for (int c = 0; c < K; ++c) for (long code = 0; code < combos; ++code) {
            long rest = code; for (int v : internal) { assigned[v] = int(rest % S); rest /= S; }
            double value = m.pi[assigned[internal[0]]];
            // Orient every edge away from internal[0] by breadth-first search.
            std::vector<int> order{internal[0]}, parent(g.leaf.size(), -1);
            for (size_t i = 0; i < order.size() && value > 0; ++i) for (int e : g.adj[order[i]]) {
                const int w = g.other(e, order[i]); if (w == parent[order[i]]) continue;
                parent[w] = order[i]; order.push_back(w);
                const double* row = &matrix[size_t(e) * K + c][assigned[order[i]] * S];
                if (g.leaf[w] >= 0) {
                    const uint32_t bits = p.code_bits[p.states[g.leaf[w]][s]]; double sum = 0;
                    for (int b = 0; b < S; ++b) if (bits >> b & 1) sum += row[b];
                    value *= sum;
                } else value *= row[assigned[w]];
            }
            site += value / K;
        }
        total += p.weights[s] * std::log(site);
    }
    return total;
}

template<int S, int SP>
static void check_engine(const Model& model, const char* alphabet, bool protein, const std::string& dir, const char* label) {
    // 1. Enumeration on five taxa with ambiguity and gaps.
    {
        auto data = simulate(model, 5, 40, 7, alphabet, 0.1);
        if (protein) { data.sequences[0][0] = 'B'; data.sequences[1][1] = 'Z'; data.sequences[2][2] = 'X'; }
        else { data.sequences[0][0] = 'R'; data.sequences[1][1] = 'Y'; data.sequences[2][2] = 'N'; }
        write_text(dir + "/five.fa", fasta(data)); write_text(dir + "/five.nwk", data.newick);
        auto alignment = Alignment::read(dir + "/five.fa", protein); auto patterns = Patterns::make(alignment);
        auto graph = Graph::read(dir + "/five.nwk", alignment.names);
        Engine<S, SP> engine(patterns, model, graph);
        const double fast = engine.compute(true), exact = enumerate(engine, patterns);
        CHECK(std::abs(fast - exact) < 2e-4 * (1 + std::abs(exact) * 1e-2), std::string(label) + " enumeration " + std::to_string(fast) + " vs " + std::to_string(exact));
    }
    // 2. Larger tree: local arrangement likelihoods equal fresh full-tree values.
    auto data = simulate(model, 40, protein ? 300 : 900, 11, alphabet, 0.05);
    write_text(dir + "/sim.fa", fasta(data)); write_text(dir + "/sim.nwk", data.newick);
    auto alignment = Alignment::read(dir + "/sim.fa", protein); auto patterns = Patterns::make(alignment);
    const auto truth = Graph::read(dir + "/sim.nwk", alignment.names);
    Engine<S, SP> engine(patterns, model, truth);
    double ll = engine.compute(true);
    omp_set_num_threads(1); Engine<S, SP> serial(patterns, model, truth); const double one = serial.compute(true); omp_set_num_threads(4);
    CHECK(one == ll, std::string(label) + " thread determinism");
    typename Engine<S, SP>::Local local; int tested = 0;
    for (size_t e = 0; e < engine.g.edges.size() && tested < 6; ++e) if (engine.is_internal(int(e))) {
        ++tested; const auto n = neighborhood(engine.g, int(e));
        for (int alternative = 0; alternative < 3; ++alternative) {
            const Move move = engine.fit_arrangement(n, alternative, 2, local);
            Engine<S, SP> moved(patterns, model, engine.g); apply_move(moved.g, move);
            const double fresh = moved.compute(false);
            CHECK(std::abs(fresh - move.likelihood) < 5e-3, std::string(label) + " local/global " + std::to_string(fresh) + " vs " + std::to_string(move.likelihood));
            if (alternative == 0) CHECK(move.likelihood >= ll - 1e-3, std::string(label) + " baseline fit must not worsen");
        }
    }
    // 3. Branch passes never decrease; Newton optimum has a small derivative.
    double previous = ll;
    for (int pass = 0; pass < 4; ++pass) { const double next = engine.branch_pass(previous); CHECK(next >= previous - 1e-6, std::string(label) + " branch pass monotone"); previous = next; }
    // 4. Recover the simulated topology after random rearrangements.
    std::mt19937 rng(5); Graph scrambled = truth; int applied = 0;
    while (applied < 12) {
        const int e = int(rng() % scrambled.edges.size());
        if (scrambled.leaf[scrambled.edges[e].u] >= 0 || scrambled.leaf[scrambled.edges[e].v] >= 0) continue;
        Move move; move.edge = e; move.alternative = 1 + int(rng() % 2); move.lengths = neighborhood(scrambled, e).lengths;
        apply_move(scrambled, move); ++applied;
    }
    CHECK(splits(scrambled) != splits(truth), std::string(label) + " scrambling changed the tree");
    Engine<S, SP> search(patterns, model, scrambled);
    SearchOptions options; options.max_rounds = 40; options.spr_radius = 0;
    auto trace = optimize_topology(search, options);
    Engine<S, SP> reference(patterns, model, truth); double best = reference.compute(true);
    for (int pass = 0; pass < 6; ++pass) best = reference.branch_pass(best);
    CHECK(trace.final_likelihood >= trace.initial_likelihood, std::string(label) + " search monotone");
    CHECK(splits(search.g) == splits(truth), std::string(label) + " NNI search recovers simulated topology");
    CHECK(trace.final_likelihood > best - 0.5, std::string(label) + " search reaches the true-tree likelihood " + std::to_string(trace.final_likelihood) + " vs " + std::to_string(best));
    // 5. A subtree moved far away needs SPR; NNI alone may not undo it.
    Graph far = truth;
    for (int repeat = 0; repeat < 30; ++repeat) {
        const int e = int(rng() % far.edges.size());
        if (far.leaf[far.edges[e].u] >= 0 || far.leaf[far.edges[e].v] >= 0) continue;
        Move move; move.edge = e; move.alternative = 1 + int(rng() % 2); move.lengths = neighborhood(far, e).lengths; apply_move(far, move);
    }
    Engine<S, SP> wide(patterns, model, far);
    SearchOptions spr; spr.max_rounds = 60; spr.spr_radius = 6; spr.spr_rounds = 6;
    auto wide_trace = optimize_topology(wide, spr);
    CHECK(wide_trace.final_likelihood > best - 0.5, std::string(label) + " NNI+SPR reaches the true-tree likelihood " + std::to_string(wide_trace.final_likelihood) + " vs " + std::to_string(best));
    CHECK(splits(wide.g) == splits(truth), std::string(label) + " NNI+SPR recovers simulated topology");
    // 6. Messages kept across rearrangements, length changes and a return to
    // an earlier tree equal a fresh evaluation of the same tree, bit for bit.
    Engine<S, SP> kept(patterns, model, truth); kept.compute(true);
    std::mt19937 change(17); Graph saved = truth; typename Engine<S, SP>::Local kept_local, fresh_local;
    auto internal_edge = [&](const Graph& g) {
        for (;;) { const int e = int(change() % g.edges.size()); if (g.leaf[g.edges[e].u] < 0 && g.leaf[g.edges[e].v] < 0) return e; }
    };
    auto rescaled = [&](double x) { return std::max(kMinLength, std::min(kMaxLength, x * (0.5 + double(change() % 1000) / 1000))); };
    int regrafts = 0;
    for (int step = 0; step < 48; ++step) {
        Graph& g = kept.g;
        switch (step % 6 == 5 ? 3 : int(change() % 3)) {
        case 0: {
            Move move; move.edge = internal_edge(g); move.alternative = 1 + int(change() % 2); move.lengths = neighborhood(g, move.edge).lengths;
            for (auto& x : move.lengths) x = rescaled(x);
            apply_move(g, move); break;
        }
        case 1: { auto& edge = g.edges[change() % g.edges.size()]; edge.length = rescaled(edge.length); break; }
        case 2: { // a random regraft; an invalid choice leaves the tree as it is
            SprMove m; m.prune_edge = int(change() % g.edges.size()); m.subtree_node = change() % 2 ? g.edges[m.prune_edge].u : g.edges[m.prune_edge].v;
            m.target_edge = int(change() % g.edges.size()); m.near_node = change() % 2 ? g.edges[m.target_edge].u : g.edges[m.target_edge].v;
            m.h_near = m.h_far = std::max(kMinLength, g.edges[m.target_edge].length / 2); m.pendant = g.edges[m.prune_edge].length;
            regrafts += apply_spr(g, m); break;
        }
        default: if (step % 12 == 5) saved = g; else g = saved; // remember a tree, later return to it
        }
        Engine<S, SP> fresh(patterns, model, g);
        CHECK(kept.likelihood() == fresh.compute(true), std::string(label) + " likelihood from kept messages");
        const auto n = neighborhood(g, internal_edge(g));
        if (step % 3 == 0) kept.prepare_all(); else kept.prepare({n.u, n.v, n.node[0], n.node[1], n.node[2], n.node[3]});
        const int alternative = int(change() % 3);
        const Move x = kept.fit_arrangement(n, alternative, 1, kept_local), y = fresh.fit_arrangement(n, alternative, 1, fresh_local);
        CHECK(x.likelihood == y.likelihood && x.lengths == y.lengths, std::string(label) + " local fit from kept messages");
    }
    CHECK(regrafts >= 3, std::string(label) + " kept-message check exercised regrafts");
    Model reshaped = model; reshaped.set_alpha(model.alpha * 1.3); kept.set_model(reshaped);
    Engine<S, SP> fresh(patterns, reshaped, kept.g);
    CHECK(kept.likelihood() == fresh.compute(false), std::string(label) + " kept messages follow a model change");
}

// Values that every form of the kernels must reproduce bit for bit.
template<int S, int SP>
static std::vector<double> probe(const Patterns& patterns, const Model& model, const Graph& graph) {
    Engine<S, SP> engine(patterns, model, graph); std::vector<double> out;
    out.push_back(engine.compute(true));
    typename Engine<S, SP>::Local local; int tested = 0;
    for (size_t e = 0; e < engine.g.edges.size() && tested < 4; ++e) if (engine.is_internal(int(e))) {
        ++tested; const auto n = neighborhood(engine.g, int(e));
        for (int alternative = 0; alternative < 3; ++alternative) {
            const Move move = engine.fit_arrangement(n, alternative, 1, local);
            out.push_back(move.likelihood); out.insert(out.end(), move.lengths.begin(), move.lengths.end());
        }
    }
    const auto mid = engine.midpoints();
    SprScanner<S, SP> scanner(engine, 3, local); tested = 0;
    for (size_t e = 0; e < engine.g.edges.size() && tested < 8; ++e) for (int s : {engine.g.edges[e].u, engine.g.edges[e].v}) {
        SprMove m = scanner.scan(int(e), s, mid);
        if (m.target_edge < 0) continue;
        ++tested; out.push_back(m.lazy);
        if (scanner.refine(m, 1)) { out.push_back(m.likelihood); out.push_back(m.h_near); out.push_back(m.h_far); out.push_back(m.pendant); }
    }
    out.push_back(engine.branch_pass(out[0]));
    return out;
}

int main(int argc, char** argv) {
    const std::string dir = argc > 1 ? argv[1] : "."; omp_set_num_threads(4);
    const std::array<double, 4> pi{{.31, .19, .27, .23}}; const std::array<double, 6> rates{{1.3, 3.1, .8, 1.1, 4.2, 1}};
    const Model gtr = Model::gtr(pi, rates, .7), lg = Model::lg(lg_frequencies(), .8);
    check_model(gtr, "GTR"); check_model(lg, "LG");
    {   // Same transition probabilities as the independently verified DNA model.
        site::Model old(pi, rates, .7); std::vector<double> p(16);
        for (double t : {1e-4, .05, .9}) for (int c = 0; c < K; ++c) {
            CHECK(std::abs(old.gamma_rates[c] - gtr.rates[c]) < 1e-14, "Gamma category rates");
            gtr.transition(t, gtr.rates[c], p.data()); const auto q = old.transition(t, old.gamma_rates[c]);
            for (int i = 0; i < 16; ++i) CHECK(std::abs(p[i] - q[i]) < 1e-11, "GTR transition agrees with dna_site_model.h");
        }
    }
    {   // A large Cartesian product with only a few observed combinations.
        // Reuse the same table after a dense input exceeded its row budget.
        Patterns patterns;
        patterns.S = 4; patterns.weights.assign(256, 1);
        Engine<4, 4> engine(patterns, gtr, Graph{});
        std::array<uint16_t, 256> left{}, right{};
        Engine<4, 4>::Src x, y;
        x.pattern = left.data(); y.pattern = right.data();
        x.distinct = y.distinct = 32;
        Engine<4, 4>::JointIndex index;
        for (unsigned shifts : {2u, 8u, 2u}) {
            for (size_t s = 0; s < left.size(); ++s) {
                left[s] = s % 32;
                right[s] = (left[s] + (s / 32) % shifts) % 32;
            }
            const bool indexed = engine.joint_rows(x, y, index);
            CHECK(indexed == (shifts == 2), "joint pattern density selection");
            if (!indexed) continue;
            CHECK(index.first.size() == 64, "distinct joint patterns");
            for (size_t s = 0; s < left.size(); ++s) {
                const size_t first = index.first.at(index.sites.at(s));
                CHECK(left[first] == left[s] && right[first] == right[s], "joint pattern collision");
            }
        }
    }
    {   // Same full-tree likelihood as the earlier DNA engine on a larger case.
        auto data = simulate(gtr, 24, 500, 3, "ACGT", 0.05);
        write_text(dir + "/cross.fa", fasta(data)); write_text(dir + "/cross.nwk", data.newick);
        auto alignment = Alignment::read(dir + "/cross.fa", false); auto patterns = Patterns::make(alignment);
        Engine<4, 4> engine(patterns, gtr, Graph::read(dir + "/cross.nwk", alignment.names));
        auto old_alignment = site::Alignment::read(dir + "/cross.fa"); auto old_patterns = site::Patterns::make(old_alignment);
        auto old_graph = site::Graph::read(dir + "/cross.nwk", old_alignment); site::Model old(pi, rates, .7);
        const double expected = site::messages(old_graph, old_patterns, old, false).likelihood, got = engine.compute(false);
        CHECK(std::abs(expected - got) < 2e-3, "DNA likelihood agrees with dna_site_tree.h " + std::to_string(got) + " vs " + std::to_string(expected));
    }
    {   // Multifurcating input is completed with minimum-length edges.
        write_text(dir + "/poly.nwk", "(a:0.1,b:0.1,c:0.2,d:0.1,(e:0.1,f:0.1,g:0.3):0.2);\n");
        auto g = Graph::read(dir + "/poly.nwk", {"a", "b", "c", "d", "e", "f", "g"});
        CHECK(g.resolved_polytomy_edges == 3 && g.edges.size() == 11, "polytomy resolution edge count");
    }
    check_engine<4, 4>(gtr, "ACGT", false, dir, "DNA");
    check_engine<20, 24>(lg, amino_acids(), true, dir, "protein");
    check_engine<20, 20>(lg, amino_acids(), true, dir, "protein, unpadded rows");
    {   // Row padding and the register form of the kernels change no bit.
        // The digest lets a build with the plain loops be compared (make check-ml).
        auto data = simulate(lg, 24, 160, 13, amino_acids(), 0.05);
        write_text(dir + "/probe.fa", fasta(data)); write_text(dir + "/probe.nwk", data.newick);
        auto alignment = Alignment::read(dir + "/probe.fa", true); auto patterns = Patterns::make(alignment);
        const auto graph = Graph::read(dir + "/probe.nwk", alignment.names);
        const auto unpadded = probe<20, 20>(patterns, lg, graph), padded = probe<20, 24>(patterns, lg, graph), loops = probe<20, 28>(patterns, lg, graph);
        CHECK(unpadded.size() > 40 && unpadded == padded && unpadded == loops, "protein row widths 20, 24 and 28 agree bit for bit");
        auto dna = Alignment::read(dir + "/cross.fa", false); auto dna_patterns = Patterns::make(dna);
        const auto dna_graph = Graph::read(dir + "/cross.nwk", dna.names);
        const auto narrow = probe<4, 4>(dna_patterns, gtr, dna_graph), wide = probe<4, 8>(dna_patterns, gtr, dna_graph);
        CHECK(narrow.size() > 40 && narrow == wide, "DNA row widths 4 and 8 agree bit for bit");
        std::ofstream digest(dir + "/digest.txt"); digest << std::hexfloat;
        for (double x : unpadded) digest << x << "\n";
        for (double x : narrow) digest << x << "\n";
    }
    if (failures) { std::cerr << failures << " ml engine check(s) failed\n"; return 1; }
    std::cout << "ml engine checks passed\n"; return 0;
}
