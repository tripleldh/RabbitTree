#pragma once

// The Sketch stage of rabbittree: BinDash sketches of every assembly, threshold
// groups with one representative each, and a subtree for every group with
// several members, built from within-group distances on shared flank
// positions and rooted by the nearest outside representative. The same stage
// can finish a whole tree from Sketch distances between the representatives.
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace rabbit_tree {

struct Samples { std::vector<std::string> paths, labels; };

// Each file represents one assembly, including all of its contigs.
enum class SampleInput { manifest, list, list_or_directory };
Samples read_samples(const std::string& path, SampleInput kind = SampleInput::manifest);

struct SketchSettings {
    std::string dnj = "ccphylo";
    int threads = 1, k = 19;
    uint32_t bins = 16384;
    uint64_t hash_seed = 42, selection_seed = 20261202;
    double threshold = .05;
};

struct Grouping {
    uint32_t groups = 0;
    std::vector<uint32_t> component;         // of every assembly, input order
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

    // Partition writes components.tsv and releases the inverted index.
    // Build the subtrees once the worker team is available, retaining the
    // sketches only when tree() will also need representative distances.
    const Grouping& partition();
    void build_subtrees(bool keep_sketches, int threads);

    // The whole tree from Sketch distances: DNJ over the representatives, the
    // group subtrees hung at them. Written to `directory`; returns its path.
    // With one group this is the tree build_subtrees() wrote.
    std::string tree(const std::string& directory);

private:
    struct State;
    std::unique_ptr<State> state_;
};

// DNJ over the given taxa from the p-distances of an alignment that holds
// exactly them, in this order. Writes distances.phy, backbone.nwk and
// summary.json to `directory` (created); returns the path of the tree.
std::string evidence_backbone(const std::vector<std::string>& taxa, const std::string& alignment,
                              const std::string& dnj, const std::string& directory, int threads);

}  // namespace rabbit_tree
