#pragma once

#include <string>

namespace rabbit_tree::ml {

struct RefineResult {
    double nni_log_likelihood, final_log_likelihood;
    int nni_accepted, spr_accepted;
};

// Refine the representative protein tree with LG+Gamma4, NNI and short SPR.
RefineResult refine(const std::string& alignment, const std::string& tree,
                    const std::string& output, int threads);

}  // namespace rabbit_tree::ml
