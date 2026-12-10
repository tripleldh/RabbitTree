#pragma once

// The Sketch stage of rabbittree: BinDash sketches of every assembly, threshold
// groups with one representative each, and a subtree for every group with
// several members, built from within-group distances on shared flank
// positions and rooted by the nearest outside representative. The same stage
// can finish a whole tree from Sketch distances between the representatives.
#include <cstdint>
#include <functional>
#include <memory>
#include <string>
#include <vector>

namespace rabbit_tree {

struct Samples { std::vector<std::string> paths, labels; };

// A tab-separated table with `taxon` and `path` columns; relative paths are
// taken from the directory of the table. At least four assemblies.
Samples read_samples(const std::string& manifest);

struct SketchSettings {
    std::string dnj = "ccphylo";
    int threads = 1, k = 19;
    uint32_t bins = 16384;
    uint64_t hash_seed = 42, selection_seed = 20261202;
    double threshold = .05;
    // Also write, per group of four or more members, the varying core columns
    // (groups/g<id>.fna), the outside distances (g<id>.outside) and group_refine.tsv.
    bool group_alignments = false;
};

struct Grouping {
    uint32_t groups = 0;
    std::vector<uint32_t> component;         // of every assembly, manifest order
    std::vector<uint32_t> representatives;   // one assembly per group, ascending
    size_t groups_with_subtrees = 0, largest_group = 0;
};

class SketchStage {
public:
    // `output` must not exist yet.
    SketchStage(const Samples& samples, const SketchSettings& settings, const std::string& output);
    ~SketchStage();
    SketchStage(const SketchStage&) = delete;
    SketchStage& operator=(const SketchStage&) = delete;

    // Sketches, groups and group subtrees. components.tsv is complete when
    // `announce` is called, long before the subtrees are; its answer tells
    // whether the sketches are still needed afterwards (for tree()). Writes
    // group_trees.tsv, summary.json and, when all assemblies form one group,
    // tree.nwk.
    const Grouping& groups(const std::function<bool(const Grouping&)>& announce);

    // The whole tree from Sketch distances: DNJ over the representatives, the
    // group subtrees hung at them. Written to `directory`; returns its path.
    // With one group this is the tree groups() wrote.
    std::string tree(const std::string& directory);

private:
    struct State;
    std::unique_ptr<State> state_;
};

// DNJ over the given taxa from the p-distances of an alignment that holds
// exactly them, in this order. Writes distances.phy, backbone.nwk and
// summary.json to `directory` (created); returns the path of the tree.
std::string evidence_backbone(const std::vector<std::string>& taxa, const std::string& alignment, bool protein,
                              const std::string& dnj, const std::string& directory, int threads);

}  // namespace rabbit_tree
