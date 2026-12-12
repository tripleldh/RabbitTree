#include "ml_refine.h"
#include "ml_search.h"

namespace rabbit_tree::ml {

RefineResult refine(const std::string& path, const std::string& tree,
                    const std::string& output, int threads) {
    omp_set_num_threads(threads);
    const auto alignment = Alignment::read(path, true);
    const auto patterns = Patterns::make(alignment);
    const auto subset = Patterns::make(alignment, 2048);
    Graph graph = Graph::read(tree, alignment.names);
    Model model = Model::lg(lg_frequencies(), 1);

    // Calibrate the DNJ branch scale and Gamma shape on evenly spaced sites.
    {
        Engine<20, 20> small(subset, model, graph);
        fit_model(small, true);
        graph = small.g;
        model = small.model;
    }
    Engine<20, 20> engine(patterns, model, graph);
    double likelihood = engine.compute(true);
    for (int pass = 0; pass < 3; ++pass) {
        const double next = engine.branch_pass(likelihood);
        if (next - likelihood < 0.5) break;
        likelihood = next;
    }
    {
        Engine<20, 20> small(subset, engine.model, engine.g);
        fit_model(small, false);
        engine.set_model(small.model);
    }
    const auto result = optimize_topology(engine, SearchOptions{});
    engine.g.write(output);
    return {result.nni_likelihood, result.final_likelihood, result.nni_accepted, result.spr_accepted};
}

}  // namespace rabbit_tree::ml
