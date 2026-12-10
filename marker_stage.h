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
#include <iosfwd>
#include <memory>
#include <string>
#include <vector>

namespace rabbit_tree {

struct MarkerSettings {
    std::string library;                 // marker library directory (markers/bac31)
    std::string hmmer;                   // HMMER bin directory; needed by search nhmmer and alignment hmmalign
    std::string search = "nhmmer";       // nhmmer: on seed windows and whole assemblies; native: the banded
                                         // profile alignment of every seed locus within this program
    std::string alignment = "search";    // search: the alignment the profile search made of a hit;
                                         // hmmalign: the call is extracted and aligned anew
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
    std::string fallback_seed = "11011011011";       // native search: last pass; empty disables it
    double fallback_seed_chance = 1e-3;
    int fallback_loci = 8;               // native search: most seed chains of a marker aligned per assembly in the last pass
    int band_width = 24, band_spread = 2;   // native search: profile columns aligned on either side of a seed, and
                                            // bases from the nearest seed per further column
    double band_posterior = 1e-4;        // native search: a locus with one profile region is aligned within the cells
                                         // its alignments pass through with at least this probability
};

struct MarkerSummary {
    size_t taxa = 0, profile_columns = 0, codon_columns = 0, complete_markers = 0, partial_markers = 0;
    double seconds = 0;
    std::string alignment_sha256;
};

class MarkerStage {
public:
    // `output` must not exist yet. Progress lines go to `log`.
    MarkerStage(std::vector<std::string> labels, std::vector<std::string> paths, const MarkerSettings& settings,
                const std::string& output, std::ostream& log);
    ~MarkerStage();
    MarkerStage(const MarkerStage&) = delete;
    MarkerStage& operator=(const MarkerStage&) = delete;

    // Searches and aligns. Writes markers.fna (all profile columns),
    // selected_markers.fna (reliable first and second codon positions),
    // phase_summary.json and metrics.json.
    const MarkerSummary& run();
    // The audit records of a finished run: calls.json, hits.json,
    // job_metrics.json and windows.json. Nothing later depends on them.
    void write_audit();

    const std::vector<std::string>& labels() const;
    const std::vector<std::string>& rows() const;        // the alignment, one row per label
    const std::vector<uint8_t>& codon_mask() const;      // per column: reliable first or second codon position

private:
    struct State;
    std::unique_ptr<State> state_;
};

}  // namespace rabbit_tree
