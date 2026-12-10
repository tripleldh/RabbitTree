#pragma once

// Model fitting and topology search on top of ml_engine.h: scale/shape/rate
// fitting on a site subset, parallel NNI rounds with dirty-edge tracking, and
// radius-limited SPR with lazy screening and exact re-evaluation. Every
// accepted batch is verified by a fresh full-tree likelihood.
#include "ml_engine.h"
#include <chrono>
#include <functional>
#include <iostream>

namespace rabbit_tree { namespace ml {

// Golden-section maximization on log(x) in [low, high]; returns the best x.
template<class F>
double golden_log(F value, double low, double high, double start, int evaluations, double* best_value = nullptr) {
    const double ratio = 0.6180339887498949;
    double a = std::log(low), b = std::log(high);
    // Shrink the bracket around the starting value to save evaluations.
    const double center = std::log(std::max(low, std::min(high, start)));
    a = std::max(a, center - 1.6); b = std::min(b, center + 1.6);
    double x1 = b - ratio * (b - a), x2 = a + ratio * (b - a);
    double f1 = value(std::exp(x1)), f2 = value(std::exp(x2));
    double best_x = f1 > f2 ? x1 : x2, best = std::max(f1, f2);
    for (int i = 2; i < evaluations; ++i) {
        if (f1 > f2) { b = x2; x2 = x1; f2 = f1; x1 = b - ratio * (b - a); f1 = value(std::exp(x1)); if (f1 > best) { best = f1; best_x = x1; } }
        else { a = x1; x1 = x2; f1 = f2; x2 = a + ratio * (b - a); f2 = value(std::exp(x2)); if (f2 > best) { best = f2; best_x = x2; } }
    }
    if (best_value) *best_value = best;
    return std::exp(best_x);
}

struct ModelFit { double scale = 1, alpha = 1, likelihood = 0; std::array<double, 6> rates{{1, 1, 1, 1, 1, 1}}; int evaluations = 0; };

// Fits a global branch-length scale, the Gamma shape and (DNA only) the GTR
// exchangeabilities on the engine's own pattern set. The engine's graph and
// model are updated in place.
template<int S, int SP>
ModelFit fit_model(Engine<S, SP>& engine, bool fit_scale, bool fit_rates, std::array<double, 6> rates, int sweeps) {
    ModelFit fit; fit.alpha = engine.model.alpha; fit.rates = rates;
    double current = engine.compute(false); ++fit.evaluations;
    auto accept = [&](double candidate) { if (candidate > current) { current = candidate; return true; } return false; };
    for (int sweep = 0; sweep < sweeps; ++sweep) {
        if (fit_scale) {
            const auto base = engine.g.edges;
            auto apply = [&](double scale) {
                for (size_t e = 0; e < base.size(); ++e) engine.g.edges[e].length = std::max(kMinLength, std::min(kMaxLength, base[e].length * scale));
                engine.lengths_changed();
            };
            double best = 0;
            const double scale = golden_log([&](double x) { apply(x); ++fit.evaluations; return engine.compute(false); }, 0.2, 8, 1, 10, &best);
            if (accept(best)) { apply(scale); fit.scale *= scale; } else apply(1);
        }
        {
            const Model before = engine.model; double best = 0;
            const double alpha = golden_log([&](double x) { Model m = before; m.set_alpha(x); engine.set_model(m); ++fit.evaluations; return engine.compute(false); },
                                            0.05, 20, before.alpha, 10, &best);
            Model m = before; if (accept(best)) { m.set_alpha(alpha); fit.alpha = alpha; }
            engine.set_model(m);
        }
        // All six coordinates move: the model renormalizes, and varying the
        // last rate rescales the other five together.
        if (fit_rates && S == 4) for (int coordinate = 0; coordinate < 6; ++coordinate) {
            const Model before = engine.model; double best = 0;
            auto build = [&](double x) {
                auto trial = fit.rates; trial[coordinate] = x;
                std::array<double, 4> pi{{before.pi[0], before.pi[1], before.pi[2], before.pi[3]}};
                return Model::gtr(pi, trial, before.alpha);
            };
            const double rate = golden_log([&](double x) { engine.set_model(build(x)); ++fit.evaluations; return engine.compute(false); },
                                           0.02, 50, fit.rates[coordinate], 8, &best);
            if (accept(best)) { fit.rates[coordinate] = rate; engine.set_model(build(rate)); } else engine.set_model(before);
        }
    }
    fit.likelihood = current;
    return fit;
}

struct SprMove {
    int prune_edge = -1, subtree_node = -1, target_edge = -1, near_node = -1;
    std::vector<int> path; // nodes walked from the pruned position to near_node
    double lazy = 0, gain = 0, likelihood = 0, h_near = 0, h_far = 0, pendant = 0;
};

// Regrafts the subtree behind `subtree_node` (seen through prune_edge) into
// target_edge. Returns false, leaving the graph untouched, when the move is
// no longer valid after earlier moves in the same batch.
inline bool apply_spr(Graph& g, const SprMove& m) {
    const int es = m.prune_edge, s = m.subtree_node, f = m.target_edge, p = g.other(es, s);
    if (g.leaf[p] >= 0) return false;
    int ea = -1, eb = -1;
    for (int e : g.adj[p]) if (e != es) (ea < 0 ? ea : eb) = e;
    if (f == es || f == ea || f == eb) return false;
    if (g.edges[f].u != m.near_node && g.edges[f].v != m.near_node) return false;
    std::vector<char> inside(g.leaf.size(), 0); std::vector<int> stack{s}; inside[s] = 1;
    while (!stack.empty()) {
        const int v = stack.back(); stack.pop_back();
        for (int e : g.adj[v]) if (e != es) { const int w = g.other(e, v); if (!inside[w]) { inside[w] = 1; stack.push_back(w); } }
    }
    if (inside[p] || inside[g.edges[f].u] || inside[g.edges[f].v]) return false;
    const int a = g.other(ea, p), b = g.other(eb, p), far = g.other(f, m.near_node);
    const double merged = std::min(kMaxLength, g.edges[ea].length + g.edges[eb].length);
    g.edges[ea] = {a, b, merged};
    g.edges[f] = {m.near_node, p, m.h_near};
    g.edges[eb] = {p, far, m.h_far};
    g.edges[es].length = m.pendant;
    g.rebuild();
    return true;
}

// Requires Engine::prepare_all() on the scanned engine.
template<int S, int SP>
class SprScanner {
public:
    using Eng = Engine<S, SP>; using Vec = typename Eng::Vec; using Ref = typename Eng::Ref; using Pre = typename Eng::Pre;
    SprScanner(const Eng& engine, int radius) : eng_(engine), radius_(radius), incoming_(radius + 1) {}

    // Best lazy insertion of one pruned subtree within the radius.
    SprMove scan(int prune_edge, int subtree_node, const typename Eng::Midpoints& mid) {
        const Graph& g = eng_.g; SprMove none;
        const int p = g.other(prune_edge, subtree_node);
        if (g.leaf[p] >= 0) return none;
        int ea = -1, eb = -1;
        for (int e : g.adj[p]) if (e != prune_edge) (ea < 0 ? ea : eb) = e;
        pendant_ = g.edges[prune_edge].length;
        // The pruned subtree meets every target in spectral form, built once.
        const Pre pruned = eng_.pre(prune_edge, subtree_node);
        tip_codes_ = pruned.codes;
        eng_.spectral_all(pruned, spectral_, subtree_e_);
        best_ = SprMove(); best_.prune_edge = prune_edge; best_.subtree_node = subtree_node; best_.lazy = -std::numeric_limits<double>::infinity();
        const double merged = std::min(kMaxLength, g.edges[ea].length + g.edges[eb].length);
        for (int side = 0; side < 2; ++side) {
            const int near_edge = side ? eb : ea, far_edge = side ? ea : eb, start = g.other(near_edge, p), behind = g.other(far_edge, p);
            if (g.leaf[start] >= 0) continue;
            eng_.carry(eng_.pre(far_edge, behind), merged, incoming_[0], local_);
            path_.assign(1, start); descend(start, near_edge, 0, mid);
        }
        return best_;
    }

    // Exact local re-evaluation with fitted insertion lengths.
    bool refine(SprMove& m, int passes) {
        const Graph& g = eng_.g; const int p = g.other(m.prune_edge, m.subtree_node);
        int ea = -1, eb = -1;
        for (int e : g.adj[p]) if (e != m.prune_edge) (ea < 0 ? ea : eb) = e;
        if (m.path.empty()) return false;
        const int start = m.path[0], near_edge = g.other(ea, p) == start ? ea : eb, far_edge = near_edge == ea ? eb : ea;
        if (g.other(near_edge, p) != start) return false;
        const double merged = std::min(kMaxLength, g.edges[ea].length + g.edges[eb].length);
        eng_.carry(eng_.pre(far_edge, g.other(far_edge, p)), merged, incoming_[0], local_);
        int via = near_edge; Vec& M = here_;
        for (size_t i = 0; i < m.path.size(); ++i) {
            const int x = m.path[i]; int onward = -1, third = -1;
            for (int e : g.adj[x]) if (e != via) {
                const bool next = i + 1 < m.path.size() ? g.other(e, x) == m.path[i + 1] : e == m.target_edge;
                (next && onward < 0 ? onward : third) = e;
            }
            if (onward < 0 || third < 0) return false;
            eng_.product(incoming_[0].src(), eng_.arrive(third, g.other(third, x)), M);
            if (i + 1 < m.path.size()) { eng_.transport(M.ref(), g.edges[onward].length, incoming_[0], local_); via = onward; }
        }
        const int x = m.path.back(), y = g.other(m.target_edge, x);
        const Ref far = eng_.view(m.target_edge, y, far_), subtree = eng_.view(m.prune_edge, m.subtree_node, subtree_);
        m.near_node = x; m.h_near = m.h_far = std::max(kMinLength, g.edges[m.target_edge].length / 2); m.pendant = g.edges[m.prune_edge].length;
        Vec& A = half_a_; Vec& B = half_b_; Vec& C = third_;
        eng_.transport(M.ref(), m.h_near, A, local_); eng_.transport(far, m.h_far, B, local_);
        for (int pass = 0; pass < passes; ++pass) {
            eng_.product(A, B, joined_); eng_.coefficients(subtree, joined_.ref(), local_.coef);
            m.pendant = local_.coef.fit(m.pendant).first; eng_.transport(subtree, m.pendant, C, local_);
            eng_.product(C, B, joined_); eng_.coefficients(M.ref(), joined_.ref(), local_.coef);
            m.h_near = local_.coef.fit(m.h_near).first; eng_.transport(M.ref(), m.h_near, A, local_);
            eng_.product(C, A, joined_); eng_.coefficients(far, joined_.ref(), local_.coef);
            auto fitted = local_.coef.fit(m.h_far); m.h_far = fitted.first; m.likelihood = fitted.second;
            if (pass + 1 < passes) eng_.transport(far, m.h_far, B, local_);
        }
        return true;
    }

private:
    const Eng& eng_; int radius_;
    typename Eng::Local local_;
    std::vector<Vec> incoming_; // message carried to the near end of the edges at each depth
    Vec here_, third_, half_a_, half_b_, joined_, far_, subtree_; // refine only
    std::vector<double> spectral_; std::vector<int32_t> subtree_e_; const uint8_t* tip_codes_ = nullptr; double pendant_ = 0;
    std::vector<int> path_; SprMove best_;

    void descend(int x, int via, int depth, const typename Eng::Midpoints& mid) {
        const Graph& g = eng_.g;
        int onward[2], count = 0;
        for (int e : g.adj[x]) if (e != via) onward[count++] = e;
        for (int k = 0; k < 2; ++k) {
            const int f = onward[k], third = onward[k ^ 1], y = g.other(f, x);
            const bool deeper = depth + 1 < radius_ && g.leaf[y] < 0;
            eng_.insertion(tip_codes_, spectral_, subtree_e_, incoming_[depth], eng_.arrive(third, g.other(third, x)),
                           eng_.pre(f, y), mid, f, y, local_.coef, deeper ? &incoming_[depth + 1] : nullptr);
            const double score = local_.coef.fit(pendant_, 2).second;
            if (score > best_.lazy) { best_.lazy = score; best_.target_edge = f; best_.near_node = x; best_.path = path_; }
            if (deeper) { path_.push_back(y); descend(y, f, depth + 1, mid); path_.pop_back(); }
        }
    }
};

struct SearchOptions {
    int max_rounds = 60;        // NNI rounds per convergence loop
    int fit_budget = 512;       // five-branch fits per NNI round
    int passes = 2;             // five-branch fitting passes
    int smooth_passes = 2;      // Jacobi branch sweeps between search phases
    int outer = 3;              // NNI-converge / smooth alternations
    double converge = 0;        // stop alternating when one pass gains less than this fraction of |logL| (0: only when nothing moves)
    int spr_radius = 0;         // 0 disables SPR
    int spr_rounds = 0;
    int spr_budget = 384;       // exact re-evaluations per SPR round
    double spr_margin = 2;      // lazy log-likelihood slack on the screening sites
    const Patterns* spr_patterns = nullptr; // optional subset for lazy screening
    bool verbose = false;
    std::ostream* log = nullptr; // where the verbose lines go; standard error when not set
    std::function<void(const Graph&, double)> after_nni; // called once with the NNI-converged tree
};
struct PhaseRecord { std::string phase; double likelihood = 0, seconds = 0; int evaluated = 0, fitted = 0, accepted = 0; };
struct SearchTrace {
    double initial_likelihood = 0, final_likelihood = 0;
    int nni_rounds = 0, nni_accepted = 0, spr_rounds = 0, spr_accepted = 0;
    std::vector<PhaseRecord> phases;
};

template<int S, int SP>
SearchTrace optimize_topology(Engine<S, SP>& engine, const SearchOptions& options) {
    using Clock = std::chrono::steady_clock;
    SearchTrace trace; const auto start = Clock::now();
    auto seconds = [&] { return std::chrono::duration<double>(Clock::now() - start).count(); };
    auto record = [&](const std::string& phase, double ll, int evaluated, int fitted, int accepted) {
        trace.phases.push_back({phase, ll, seconds(), evaluated, fitted, accepted});
        if (options.verbose) (options.log ? *options.log : std::cerr) << "ml_search " << phase << " logL=" << std::setprecision(12) << ll << " evaluated=" << evaluated
            << " fitted=" << fitted << " accepted=" << accepted << " seconds=" << std::setprecision(4) << seconds() << "\n";
    };
    double ll = engine.likelihood(); trace.initial_likelihood = ll;
    auto smooth = [&](int passes) {
        for (int pass = 0; pass < passes; ++pass) {
            const double next = engine.branch_pass(ll); const bool done = next - ll < 0.05; ll = next;
            record("branch_pass", ll, int(engine.g.edges.size()), 0, 0);
            if (done) break;
        }
    };
    std::vector<int> touched; // nodes next to accepted moves since the last SPR scan
    // A full round, then rounds restricted to the neighbourhood of accepted
    // moves until that frontier is exhausted. The next full round (after
    // branch smoothing) is the convergence check.
    auto nni_converge = [&]() {
        int accepted_total = 0; std::vector<int> active;
        for (int round = 0; round < options.max_rounds; ++round) {
            auto result = engine.nni_round(ll, active, options.fit_budget, options.passes);
            ll = result.after; ++trace.nni_rounds; trace.nni_accepted += result.accepted; accepted_total += result.accepted;
            record(active.empty() ? "nni_full" : "nni_local", ll, result.screened, result.fitted, result.accepted);
            if (!result.accepted) break;
            const Graph& g = engine.g;
            for (auto& move : result.chosen) { touched.push_back(g.edges[move.edge].u); touched.push_back(g.edges[move.edge].v); } std::vector<int> distance(g.leaf.size(), -1), queue;
            for (auto& move : result.chosen) for (int v : {g.edges[move.edge].u, g.edges[move.edge].v}) if (distance[v] < 0) { distance[v] = 0; queue.push_back(v); }
            for (size_t i = 0; i < queue.size(); ++i) { const int v = queue[i]; if (distance[v] >= 3) continue;
                for (int e : g.adj[v]) { const int w = g.other(e, v); if (distance[w] < 0) { distance[w] = distance[v] + 1; queue.push_back(w); } } }
            active.clear();
            for (size_t e = 0; e < g.edges.size(); ++e) if (distance[g.edges[e].u] >= 0 && distance[g.edges[e].v] >= 0 && engine.is_internal(int(e))) active.push_back(int(e));
        }
        return accepted_total;
    };
    // `region` (empty = whole tree) limits pruning to subtrees attached or
    // rooted at the listed nodes.
    auto spr_round = [&](const std::vector<char>& region) {
        const Graph& g = engine.g;
        std::unique_ptr<Engine<S, SP>> subset; const Engine<S, SP>* screen = &engine; double screen_ll = ll;
        if (options.spr_patterns) { subset.reset(new Engine<S, SP>(*options.spr_patterns, engine.model, g)); screen_ll = subset->compute(true); screen = subset.get(); }
        engine.prepare_all();
        std::vector<std::pair<int, int>> prunes;
        for (size_t e = 0; e < g.edges.size(); ++e) for (int s : {g.edges[e].u, g.edges[e].v}) {
            const int p = g.other(int(e), s);
            if (g.leaf[p] < 0 && (region.empty() || region[p] || region[s])) prunes.push_back({int(e), s});
        }
        const auto mid = screen->midpoints();
        std::vector<SprMove> found(prunes.size());
        #pragma omp parallel
        {
            SprScanner<S, SP> scanner(*screen, options.spr_radius);
            #pragma omp for schedule(dynamic, 4)
            for (long j = 0; j < long(prunes.size()); ++j) found[j] = scanner.scan(prunes[j].first, prunes[j].second, mid);
        }
        std::vector<SprMove> kept;
        for (auto& m : found) if (m.target_edge >= 0 && m.lazy > screen_ll - options.spr_margin) kept.push_back(m);
        std::sort(kept.begin(), kept.end(), [](const SprMove& a, const SprMove& b) { return a.lazy != b.lazy ? a.lazy > b.lazy : a.prune_edge < b.prune_edge; });
        if (int(kept.size()) > options.spr_budget) kept.resize(options.spr_budget);
        std::vector<char> valid(kept.size(), 0);
        #pragma omp parallel
        {
            SprScanner<S, SP> scanner(engine, options.spr_radius);
            #pragma omp for schedule(dynamic, 1)
            for (long j = 0; j < long(kept.size()); ++j) { valid[j] = scanner.refine(kept[j], options.passes); kept[j].gain = kept[j].likelihood - ll; }
        }
        std::vector<SprMove> ranked;
        for (size_t j = 0; j < kept.size(); ++j) if (valid[j] && kept[j].gain > 1e-2) ranked.push_back(kept[j]);
        std::sort(ranked.begin(), ranked.end(), [](const SprMove& a, const SprMove& b) { return a.gain != b.gain ? a.gain > b.gain : a.prune_edge < b.prune_edge; });
        std::vector<char> used(g.leaf.size(), 0); std::vector<SprMove> chosen;
        for (auto& m : ranked) {
            const int p = g.other(m.prune_edge, m.subtree_node);
            std::vector<int> touched{p, m.subtree_node, g.other(m.target_edge, m.near_node)};
            for (int e : g.adj[p]) touched.push_back(g.other(e, p));
            touched.insert(touched.end(), m.path.begin(), m.path.end());
            bool conflict = false; for (int v : touched) conflict |= used[v] != 0;
            if (conflict) continue;
            chosen.push_back(m); for (int v : touched) used[v] = 1;
        }
        const int evaluated = int(prunes.size()), fitted = int(kept.size());
        const Graph original = engine.g; int accepted = 0;
        while (!chosen.empty()) {
            engine.g = original; int applied = 0;
            for (auto& m : chosen) applied += apply_spr(engine.g, m) ? 1 : 0;
            const double score = engine.likelihood();
            if (applied && score > ll + 1e-2) {
                ll = score; accepted = applied;
                for (auto& m : chosen) {
                    touched.push_back(m.subtree_node); touched.push_back(g.other(m.prune_edge, m.subtree_node));
                    touched.push_back(m.near_node); touched.insert(touched.end(), m.path.begin(), m.path.end());
                }
                break;
            }
            chosen.resize(chosen.size() / 2);
        }
        if (!accepted) { engine.g = original; ll = engine.likelihood(); }
        ++trace.spr_rounds; trace.spr_accepted += accepted;
        record("spr", ll, evaluated, fitted, accepted);
        return accepted;
    };
    for (int outer = 0; outer < options.outer; ++outer) {
        const double before = ll;
        const int accepted = nni_converge();
        smooth(options.smooth_passes);
        if (!accepted || ll - before < options.converge * std::abs(ll)) break;
    }
    if (options.after_nni) options.after_nni(engine.g, ll);
    // The first SPR round scans every subtree; later rounds rescan only
    // subtrees within reach of what the previous round changed.
    std::vector<char> region;
    if (options.spr_radius > 0) for (int round = 0; round < options.spr_rounds; ++round) {
        touched.clear();
        if (!spr_round(region)) break;
        nni_converge(); smooth(options.smooth_passes);
        const Graph& g = engine.g; std::vector<int> distance(g.leaf.size(), -1), queue;
        for (int v : touched) if (distance[v] < 0) { distance[v] = 0; queue.push_back(v); }
        for (size_t i = 0; i < queue.size(); ++i) { const int v = queue[i]; if (distance[v] > options.spr_radius) continue;
            for (int e : g.adj[v]) { const int w = g.other(e, v); if (distance[w] < 0) { distance[w] = distance[v] + 1; queue.push_back(w); } } }
        region.assign(g.leaf.size(), 0);
        for (int v : queue) region[v] = 1;
    }
    trace.final_likelihood = ll;
    return trace;
}

}} // namespace rabbit_tree::ml
