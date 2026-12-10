// Native DNA (GTR+G4) or protein (LG+G4) likelihood refinement of an existing
// complete tree: the stage behind ml_refine.h.
#include "ml_refine.h"
#include "group_trees.h"
#include "ml_search.h"

namespace rabbit_tree { namespace ml {

template<int S, int SP>
static RefineResult run(const RefineOptions& o, std::ostream& log) {
    using Clock = std::chrono::steady_clock;
    const auto start = Clock::now();
    auto elapsed = [&] { return std::chrono::duration<double>(Clock::now() - start).count(); };
    std::vector<std::pair<std::string, double>> timing;
    auto mark = [&](const std::string& name, double since) { timing.push_back({name, elapsed() - since}); };
    const bool protein = S == 20;
    double t0 = elapsed();
    auto alignment = Alignment::read(o.alignment, protein);
    alignment.constant_sites = o.constant_sites;
    if (!(alignment.constant_sites >= 0) || !std::isfinite(alignment.constant_sites)) throw std::runtime_error("Invalid number of constant sites");
    const auto patterns = Patterns::make(alignment), subset = Patterns::make(alignment, size_t(o.model_sites ? o.model_sites : protein ? 2048 : 4096));
    Graph graph = Graph::read(o.tree, alignment.names);
    mark("read_input", t0);
    std::array<double, 6> rates{{1, 1, 1, 1, 1, 1}};
    const auto empirical = alignment.frequencies();
    Model model = protein ? Model::lg(o.frequencies == "empirical" ? empirical : lg_frequencies(), 1)
                          : Model::gtr({{empirical[0], empirical[1], empirical[2], empirical[3]}}, rates, 1);
    log << "ml_refine leaves=" << alignment.names.size() << " columns=" << alignment.columns << " patterns=" << patterns.size()
              << " states=" << S << " resolved_polytomy_edges=" << graph.resolved_polytomy_edges << "\n";
    // Distance-tree lengths are not model lengths: fit their common scale,
    // the Gamma shape and (DNA) exchangeabilities on evenly spaced sites.
    t0 = elapsed();
    ModelFit first;
    {
        Engine<S, SP> small(subset, model, graph);
        first = fit_model(small, true, !protein, rates, protein ? 1 : 3);
        graph = small.g; model = small.model; rates = first.rates;
    }
    mark("model_fit_initial", t0);
    Engine<S, SP> engine(patterns, model, graph);
    t0 = elapsed();
    double likelihood = engine.compute(true);
    const double fitted_start = likelihood;
    std::vector<double> branch_trace{likelihood};
    for (int pass = 0; pass < o.branch_passes; ++pass) {
        const double next = engine.branch_pass(likelihood); const bool done = next - likelihood < 0.5;
        likelihood = next; branch_trace.push_back(likelihood);
        if (done) break;
    }
    mark("branch_lengths_initial", t0);
    t0 = elapsed();
    ModelFit second;
    {
        Engine<S, SP> small(subset, engine.model, engine.g);
        second = fit_model(small, false, !protein, rates, protein ? 1 : 2);
        rates = second.rates; engine.set_model(small.model);
    }
    mark("model_fit_second", t0);
    log << "ml_refine alpha=" << engine.model.alpha << " scale=" << first.scale << " logL_start=" << std::setprecision(12) << fitted_start
              << " after_lengths=" << likelihood << " seconds=" << std::setprecision(4) << elapsed() << "\n";
    SearchTrace trace;
    t0 = elapsed();
    Patterns spr_subset;
    SearchOptions search; search.max_rounds = o.max_rounds; search.fit_budget = o.fit_budget; search.outer = o.outer;
    search.spr_radius = o.spr_radius; search.spr_rounds = o.spr_rounds; search.spr_budget = o.spr_budget; search.verbose = true; search.log = &log;
    search.converge = o.converge;
    if (!(search.converge >= 0 && search.converge < 1)) throw std::runtime_error("Invalid convergence fraction");
    double nni_likelihood = 0, nni_seconds = 0;
    if (!o.checkpoint.empty()) search.after_nni = [&](const Graph& g, double ll) { g.write(o.checkpoint); nni_likelihood = ll; nni_seconds = elapsed(); };
    if (o.spr_sites > 0 && size_t(o.spr_sites) < alignment.columns) { spr_subset = Patterns::make(alignment, size_t(o.spr_sites)); search.spr_patterns = &spr_subset; }
    if (!o.search) { search.max_rounds = 0; search.outer = 1; search.spr_radius = 0; }
    trace = optimize_topology(engine, search);
    mark("topology_search", t0);
    engine.g.write(o.output);
    if (!o.outside.empty()) rabbit_tree::root_by_outside(o.output, o.outside);
    std::ofstream report(o.report);
    if (!report) throw std::runtime_error("Cannot write report");
    report << std::setprecision(15) << "{\n\"method\":\"native " << (protein ? "LG" : "GTR") << "+Gamma4 parallel NNI" << (o.spr_radius > 0 ? "+SPR" : "") << "\",\n"
           << "\"external_inference\":false,\n\"leaves\":" << alignment.names.size() << ",\n\"columns\":" << alignment.columns
           << ",\n\"patterns\":" << patterns.size() << ",\n\"states\":" << S << ",\n\"threads\":" << o.threads
           << ",\n\"model_sites\":" << subset.columns << ",\n\"resolved_polytomy_edges\":" << graph.resolved_polytomy_edges
           << ",\n\"stored_messages_gib\":" << engine.stored_gib()
           << ",\n\"nni_stage_log_likelihood\":" << nni_likelihood << ",\n\"nni_stage_seconds\":" << nni_seconds
           << ",\n\"branch_scale\":" << first.scale << ",\n\"alpha\":" << engine.model.alpha << ",\n\"frequencies\":[";
    for (int a = 0; a < S; ++a) report << (a ? "," : "") << engine.model.pi[a];
    report << "],\n\"relative_exchangeabilities_AC_AG_AT_CG_CT_GT\":[";
    for (int k = 0; k < 6; ++k) report << (k ? "," : "") << (protein ? 0. : rates[k]);
    report << "],\n\"start_log_likelihood_fitted_model\":" << fitted_start << ",\n\"initial_branch_trace\":[";
    for (size_t i = 0; i < branch_trace.size(); ++i) report << (i ? "," : "") << branch_trace[i];
    report << "],\n\"search_initial_log_likelihood\":" << trace.initial_likelihood << ",\n\"final_log_likelihood\":" << trace.final_likelihood
           << ",\n\"nni_rounds\":" << trace.nni_rounds << ",\n\"nni_accepted\":" << trace.nni_accepted
           << ",\n\"spr_rounds\":" << trace.spr_rounds << ",\n\"spr_accepted\":" << trace.spr_accepted
           << ",\n\"spr_radius\":" << o.spr_radius << ",\n\"spr_screening_sites\":" << (search.spr_patterns ? spr_subset.columns : alignment.columns)
           << ",\n\"phases\":[";
    for (size_t i = 0; i < trace.phases.size(); ++i) {
        const auto& p = trace.phases[i];
        report << (i ? "," : "") << "\n{\"phase\":\"" << p.phase << "\",\"log_likelihood\":" << p.likelihood << ",\"seconds\":" << p.seconds
               << ",\"evaluated\":" << p.evaluated << ",\"fitted\":" << p.fitted << ",\"accepted\":" << p.accepted << "}";
    }
    report << "],\n\"stage_seconds\":{";
    for (size_t i = 0; i < timing.size(); ++i) report << (i ? "," : "") << "\"" << timing[i].first << "\":" << timing[i].second;
    report << "},\n\"seconds_alignment_to_tree\":" << elapsed() << "\n}\n";
    report.close();
    if (!report) throw std::runtime_error("Cannot write report");
    log << "ml_refine final logL=" << std::setprecision(12) << trace.final_likelihood << " seconds=" << std::setprecision(4) << elapsed() << "\n";
    log.flush();
    RefineResult result;
    result.start_log_likelihood = fitted_start; result.nni_log_likelihood = nni_likelihood; result.final_log_likelihood = trace.final_likelihood;
    result.nni_accepted = trace.nni_accepted; result.spr_accepted = trace.spr_accepted; result.seconds = elapsed();
    return result;
}

RefineResult refine(const RefineOptions& o, std::ostream& log) {
    if (o.type != "dna" && o.type != "protein") throw std::runtime_error("The alignment type must be dna or protein");
    if (o.frequencies != "model" && o.frequencies != "empirical") throw std::runtime_error("Frequencies must be model or empirical");
    if (o.threads < 1) throw std::runtime_error("Positive thread count required");
    omp_set_num_threads(o.threads);
    return o.type == "protein" ? run<20, 20>(o, log) : run<4, 4>(o, log);
}

}}  // namespace rabbit_tree::ml
