#pragma once

// Native DNA (GTR+Gamma4) or protein (LG+Gamma4) likelihood refinement of an
// existing complete tree: parallel NNI, then radius-limited SPR. Inputs are an
// alignment and a start tree only; no reference tree, taxonomy or external
// engine is used.
#include <iosfwd>
#include <string>

namespace rabbit_tree { namespace ml {

struct RefineOptions {
    std::string alignment, tree, output, report;
    std::string type = "dna";            // dna or protein
    std::string frequencies = "model";   // model or empirical (protein)
    std::string checkpoint;              // tree after NNI convergence, before SPR
    std::string outside;                 // name<TAB>distance per leaf: the output is rooted by placing that lineage
    double converge = 0, constant_sites = 0;
    int threads = 32, model_sites = 0, branch_passes = 3, max_rounds = 60, fit_budget = 512, outer = 3;
    int spr_radius = 0, spr_rounds = 0, spr_sites = 0, spr_budget = 384;
    bool search = true;
};

struct RefineResult {
    double start_log_likelihood = 0;     // start tree, fitted model
    double nni_log_likelihood = 0;       // when a checkpoint was asked for
    double final_log_likelihood = 0;
    int nni_accepted = 0, spr_accepted = 0;
    double seconds = 0;
};

// Refines with o.threads threads of the calling thread's team, writes the tree
// and the report, and sends progress lines to `log`. Throws on failure.
RefineResult refine(const RefineOptions& o, std::ostream& log);

}}  // namespace rabbit_tree::ml
