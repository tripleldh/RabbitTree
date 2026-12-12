#pragma once

// The marker stage of rabbittree: the 31 bacterial DNA markers of every given
// assembly, found by positional seeds and a nucleotide profile search, and
// aligned to the fixed profile columns.
//
// Seed windows are candidates, not accepted marker calls. Markers without a
// significant hit are looked for again with shorter seeds, and at last in the
// whole assembly. This prefilter is heuristic: retaining a hit does not prove
// that an unseeded second copy cannot exist. No tree, taxonomy or reference
// score is consulted.
#include <cstdint>
#include <functional>
#include <memory>
#include <string>
#include <vector>

namespace rabbit_tree {

struct MarkerSettings {
    std::string library;                 // marker library directory (markers/bac31)
    int threads = 1;
    double dp_memory_gib = 24;           // estimated working sets of concurrent profile searches and alignments
    // Bases read by a seed (1) within its span; the default follows the first
    // two positions of six codons. A seed must read the same from both ends.
    // The chance is that of seed chains per assembly base and reference
    // strand that a candidate region may still be explained by.
    std::string seed = "11011011011011011";
    double seed_chance = 1e-9;
    std::string sensitive_seed = "11011011011011";   // second pass over markers still missing; empty disables it
    double sensitive_seed_chance = 1e-7;
};


class MarkerStage {
public:
    // `output` must not exist yet.
    MarkerStage(std::vector<std::string> labels, std::vector<std::string> paths, const MarkerSettings& settings,
                const std::string& output);
    ~MarkerStage();
    MarkerStage(const MarkerStage&) = delete;
    MarkerStage& operator=(const MarkerStage&) = delete;

    // Starts the subtree worker after the primary search when sharing cores.
    void run(const std::function<void()>& primary_search_done);

    const std::vector<std::string>& labels() const;
    const std::vector<std::string>& rows() const;        // the alignment, one row per label
    const std::vector<uint8_t>& codon_mask() const;      // per column: reliable first or second codon position

private:
    struct State;
    std::unique_ptr<State> state_;
};

}  // namespace rabbit_tree
