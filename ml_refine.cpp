// rabbittree-ml-refine: native DNA (GTR+G4) or protein (LG+G4) likelihood
// refinement of an existing complete tree. Inputs are an alignment and a
// start tree only; no reference tree, taxonomy or external engine is used.
#include "allocator.h"
#include "group_trees.h"
#include "ml_search.h"

using namespace rabbit_tree::ml;

struct Options {
    std::string alignment, tree, output, report, type = "dna", frequencies = "model", checkpoint, converge = "0", outside, constant_sites = "0";
    int threads = 32, model_sites = 0, branch_passes = 3, max_rounds = 60, fit_budget = 512, outer = 3;
    int spr_radius = 0, spr_rounds = 0, spr_sites = 0, spr_budget = 384;
    bool search = true;
};

template<int S, int SP>
int run(const Options& o) {
    using Clock = std::chrono::steady_clock;
    const auto start = Clock::now();
    auto elapsed = [&] { return std::chrono::duration<double>(Clock::now() - start).count(); };
    std::vector<std::pair<std::string, double>> timing;
    auto mark = [&](const std::string& name, double since) { timing.push_back({name, elapsed() - since}); };
    const bool protein = S == 20;
    double t0 = elapsed();
    auto alignment = Alignment::read(o.alignment, protein);
    { size_t used = 0; alignment.constant_sites = std::stod(o.constant_sites, &used);
      if (used != o.constant_sites.size() || !(alignment.constant_sites >= 0) || !std::isfinite(alignment.constant_sites)) throw std::runtime_error("Invalid --constant-sites"); }
    const auto patterns = Patterns::make(alignment), subset = Patterns::make(alignment, size_t(o.model_sites ? o.model_sites : protein ? 2048 : 4096));
    Graph graph = Graph::read(o.tree, alignment.names);
    mark("read_input", t0);
    std::array<double, 6> rates{{1, 1, 1, 1, 1, 1}};
    const auto empirical = alignment.frequencies();
    Model model = protein ? Model::lg(o.frequencies == "empirical" ? empirical : lg_frequencies(), 1)
                          : Model::gtr({{empirical[0], empirical[1], empirical[2], empirical[3]}}, rates, 1);
    std::cerr << "ml_refine leaves=" << alignment.names.size() << " columns=" << alignment.columns << " patterns=" << patterns.size()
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
    std::cerr << "ml_refine alpha=" << engine.model.alpha << " scale=" << first.scale << " logL_start=" << std::setprecision(12) << fitted_start
              << " after_lengths=" << likelihood << " seconds=" << std::setprecision(4) << elapsed() << "\n";
    SearchTrace trace;
    t0 = elapsed();
    Patterns spr_subset;
    SearchOptions search; search.max_rounds = o.max_rounds; search.fit_budget = o.fit_budget; search.outer = o.outer;
    search.spr_radius = o.spr_radius; search.spr_rounds = o.spr_rounds; search.spr_budget = o.spr_budget; search.verbose = true;
    { size_t used = 0; search.converge = std::stod(o.converge, &used); if (used != o.converge.size() || !(search.converge >= 0 && search.converge < 1)) throw std::runtime_error("Invalid --converge"); }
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
    std::cerr << "ml_refine final logL=" << std::setprecision(12) << trace.final_likelihood << " seconds=" << std::setprecision(4) << elapsed() << "\n";
    return 0;
}

int main(int argc, char** argv) {
    rabbit_tree::settle_allocator();
    try {
        std::map<std::string, std::string> given;
        for (int i = 1; i < argc; ++i) {
            const std::string key = argv[i];
            if (key == "--help" || key == "-h") {
                std::cout << "rabbittree-ml-refine --alignment ALN.fasta --type dna|protein --tree START.nwk --output OUT.nwk --report OUT.json\n"
                             "  [--threads 32] [--model-sites 0 (auto: 4096 DNA, 2048 protein)] [--branch-passes 3] [--max-rounds 60] [--fit-budget 512] [--outer 3] [--converge 0]\n"
                             "  [--checkpoint-tree FILE: tree after NNI convergence, before SPR]\n"
                             "  [--constant-sites N: constant columns omitted from the alignment (spread over the states by frequency)]\n"
                             "  [--outside FILE: root the output by least-squares placement of the lineage whose distances to every leaf\n"
                             "   are listed in FILE (name<TAB>distance)]\n"
                             "  [--spr-radius 0 --spr-rounds 0 --spr-sites 0 --spr-budget 384] [--frequencies model|empirical] [--search 1]\n";
                return 0;
            }
            if (i + 1 == argc || key.rfind("--", 0) != 0 || given.count(key)) throw std::runtime_error("Invalid or duplicate option: " + key);
            given[key] = argv[++i];
        }
        Options o;
        auto text = [&](const char* key, std::string& target, bool required) {
            auto it = given.find(key);
            if (it == given.end()) { if (required) throw std::runtime_error(std::string("Missing ") + key); return; }
            target = it->second; given.erase(it);
        };
        auto integer = [&](const char* key, int& target, int low, int high) {
            auto it = given.find(key); if (it == given.end()) return;
            size_t end = 0; const int value = std::stoi(it->second, &end);
            if (end != it->second.size() || value < low || value > high) throw std::runtime_error(std::string("Invalid ") + key);
            target = value; given.erase(it);
        };
        text("--alignment", o.alignment, true); text("--tree", o.tree, true); text("--output", o.output, true); text("--report", o.report, true);
        text("--type", o.type, false); text("--frequencies", o.frequencies, false);
        text("--checkpoint-tree", o.checkpoint, false); text("--converge", o.converge, false);
        text("--outside", o.outside, false); text("--constant-sites", o.constant_sites, false);
        integer("--threads", o.threads, 1, 1024); integer("--model-sites", o.model_sites, 0, 100000000);
        integer("--branch-passes", o.branch_passes, 0, 50); integer("--max-rounds", o.max_rounds, 0, 1000);
        integer("--fit-budget", o.fit_budget, 1, 1000000); integer("--outer", o.outer, 1, 20);
        integer("--spr-radius", o.spr_radius, 0, 30); integer("--spr-rounds", o.spr_rounds, 0, 100);
        integer("--spr-sites", o.spr_sites, 0, 100000000); integer("--spr-budget", o.spr_budget, 1, 1000000);
        int search = 1; integer("--search", search, 0, 1); o.search = search != 0;
        if (!given.empty()) throw std::runtime_error("Unknown option: " + given.begin()->first);
        if (o.type != "dna" && o.type != "protein") throw std::runtime_error("--type must be dna or protein");
        if (o.frequencies != "model" && o.frequencies != "empirical") throw std::runtime_error("--frequencies must be model or empirical");
        omp_set_num_threads(o.threads);
        return o.type == "protein" ? run<20, 20>(o) : run<4, 4>(o);
    } catch (const std::exception& error) { std::cerr << "ml_refine: " << error.what() << '\n'; return 1; }
}
