#pragma once

#include <map>
#include "bindash_index.h"
#include "bindash_components.h"
#include "flank_sketch.h"
#include "fasta_reader.h"
#include "phylip_rows.h"
#include <zlib.h>
#include <omp.h>
#include <algorithm>
#include <atomic>
#include <cmath>
#include <climits>
#include <exception>
#include <fstream>
#include <iomanip>
#include <memory>
#include <numeric>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "core_flanks.h"

namespace rabbit_tree {
class SketchStore {
protected:
    uint32_t bins_, groups_, words_;
    int k_;
    uint64_t seed_;
    std::vector<SketchInfo> metadata_;
    rabbit_numa::Vector<uint64_t> packed_;
    std::vector<double> distances_;
    std::unique_ptr<rabbit_bindash::Prepared> prepared_;
    std::vector<rabbit_tree::FlankSketch> flanks_;
    std::unique_ptr<CoreFlanks> core_;
    std::vector<uint32_t> flank_components_;
    double flank_threshold_ = 0;
    uint32_t min_shared_ = 0, max_bin_differences_ = 0;
    std::vector<uint32_t> bin_differences_;
    bool ready_ = false;
    void check(const std::vector<uint32_t>& ids) const {
        if (!ready_) throw std::runtime_error("Store has not completed building");
        for (auto id : ids) if (id >= names.size()) throw std::out_of_range("sample ID");
    }
    const uint64_t* row(uint32_t i) const {
        return prepared_ ? prepared_->data.signatures(i) : packed_.data() + size_t(i) * words_;
    }
public:
    double distance(uint32_t i, uint32_t j) const {
        auto bin_distance = [&] { return distances_[Sketch::BinDash::countSameBits(row(i), row(j), groups_, 16)]; };
        if (flanks_.empty() || i == j || flank_components_[i] != flank_components_[j]) return bin_distance();
        // In each bin an unequal pair differs from its common pivot on at
        // least one side. A certified pair can go straight to its flank data.
        const bool certified = uint64_t(bin_differences_[i]) + bin_differences_[j] <= max_bin_differences_;
        const double mash = certified ? 0.0 : bin_distance();
        if (!certified && mash > flank_threshold_) return mash;
        auto counts = core_ ? core_->compare(i, j) : FlankSketch::Counts{};
        if (counts.shared < min_shared_) counts = flanks_[i].compare(flanks_[j]);
        if (counts.shared < min_shared_) return certified ? bin_distance() : mash;
        const double fraction = double(counts.differences) / (counts.shared * rabbit_tree::FlankSketch::middle_bases);
        if (fraction >= 0.75) return certified ? bin_distance() : mash;
        return counts.differences ? std::min(1.0, -0.75 * std::log1p(-4.0 * fraction / 3.0)) : 0.0;
    }
    std::vector<std::string> names;
    SketchStore(uint32_t bins, int k, uint64_t seed)
        : bins_(bins), groups_(bins / 64), words_(groups_ * 16), k_(k), seed_(seed), distances_(bins + 1) {
        if (!bins || bins % 64 || k <= 0 || k > 32) throw std::invalid_argument("invalid bins/k");
        const double p = std::ldexp(1.0, -16);
        for (uint32_t m = 0; m <= bins; ++m) {
            const double j = std::clamp((double(m) / bins - p) / (1.0 - p), 0.0, 1.0);
            distances_[m] = j >= 1 ? 0 : j <= 0 ? 1 : std::clamp(-std::log(2*j/(1+j)) / k, 0.0, 1.0);
        }
    }
    void build(const std::vector<std::string>& paths, const std::vector<std::string>& labels,
               int threads) {
        if (threads <= 0 || paths.empty() || paths.size() != labels.size() || paths.size() > INT_MAX)
            throw std::invalid_argument("invalid build input");
        if (!names.empty()) throw std::runtime_error("Store can only be built once");
        names = labels;
        metadata_.resize(paths.size());
        for (size_t i = 0; i < paths.size(); ++i) metadata_[i].fileName = paths[i];
        rabbit_bindash::Builder builder(paths.size(), bins_, k_, seed_);
        std::vector<std::exception_ptr> errors(paths.size());
        #pragma omp parallel num_threads(threads)
        {
            // These workers finish reading after partitioning. Free their
            // chromosome buffers before marker search starts on a new team.
            FastaReader reader;
            std::unique_ptr<Sketch::BinDash> scratch;
            reader.prepare();
            #pragma omp for schedule(dynamic)
            for (size_t i = 0; i < paths.size(); ++i) {
                try {
                    if (!scratch) scratch = std::make_unique<Sketch::BinDash>(groups_, k_, 16, seed_);
                    auto& sketch = *scratch;
                    if (!reader.open(paths[i])) throw std::runtime_error("cannot open " + paths[i]);
                    int length;
                    uint64_t total = 0;
                    while ((length = reader.next()) >= 0) {
                        sketch.update(reader.bases(), uint64_t(length)); total += length;
                    }
                    if (length < -1 || reader.failed() || !total) throw std::runtime_error("invalid/empty FASTA " + paths[i]);
                    metadata_[i].totalSeqLength = total;
                    builder.finishSketch(sketch, uint32_t(i));
                } catch (...) { errors[i] = std::current_exception(); }
                reader.close();
            }
        }
        for (const auto& error : errors) if (error) std::rethrow_exception(error);
        prepared_ = builder.finish(threads);
        ready_ = true;
    }
    std::vector<uint32_t> components(double threshold, int threads) {
        if (threads <= 0 || !std::isfinite(threshold) || threshold < 0 || threshold > 1)
            throw std::invalid_argument("invalid threshold/thread count");
        if (!ready_) throw std::runtime_error("Store has not completed building");
        if (!prepared_) throw std::runtime_error("index required for components");
        return rabbit_bindash::connectedComponents(*prepared_, threads, threshold);
    }
    void build_flanks(const std::vector<uint32_t>& components, double threshold, int threads) {
        if (!ready_ || !flanks_.empty())
            throw std::runtime_error("Flank sketches require an unused BinDash distance store");
        if (threads <= 0 || components.size() != names.size() || !std::isfinite(threshold) ||
            threshold < 0 || threshold > 1)
            throw std::invalid_argument("Invalid flank grouping, threshold or threads");
        for (auto id : components) if (id >= names.size()) throw std::invalid_argument("Invalid component ID");
        std::vector<rabbit_tree::FlankSketch> sketches(names.size());
        if (bins_ > UINT32_MAX / 4) throw std::invalid_argument("Flank budget overflows");
        const uint32_t budget = 4 * bins_;
        const uint32_t minimum = uint32_t(std::ceil(std::sqrt(double(budget))));
        // Sketches are made and dropped component by component; only a
        // component without a shared core keeps them for pairwise use.
        auto core = std::make_unique<CoreFlanks>();
        core->build(sketches, metadata_, components, (k_ + 1) / 2, seed_, budget, minimum, threads, true, true);
        // Use the same distance lookup for threshold ties.
        const auto at = std::lower_bound(distances_.begin(), distances_.end(), threshold, std::greater<double>());
        max_bin_differences_ = bins_ - uint32_t(at - distances_.begin());
        std::vector<uint32_t> pivot(names.size(), UINT32_MAX);
        for (uint32_t i = 0; i < names.size(); ++i)
            if (pivot[components[i]] == UINT32_MAX) pivot[components[i]] = i;
        bin_differences_.assign(names.size(), 0);
        #pragma omp parallel for num_threads(threads) schedule(static)
        for (size_t i = 0; i < names.size(); ++i) {
            const uint32_t p = pivot[components[i]];
            if (p != i) bin_differences_[i] = bins_ - uint32_t(Sketch::BinDash::countSameBits(row(i), row(p), groups_, 16));
        }
        flank_components_ = components;
        min_shared_ = minimum;
        flank_threshold_ = threshold;
        flanks_ = std::move(sketches);
        core_ = std::move(core);
    }
    // One exact BinDash count per equal (bin, signature) in the existing
    // postings. These distances are between different groups, before flanks.
    std::vector<uint32_t> nearest_outgroups(const std::vector<uint32_t>& reps,
                                            const std::vector<uint32_t>& queries, int threads) const {
        check(reps);
        if (!prepared_ || threads < 1) throw std::invalid_argument("Indexed outgroup lookup requires a live index and positive thread count");
        std::vector<bool> requested(reps.size());
        for (uint32_t g : queries) {
            if (g >= reps.size() || requested[g]) throw std::invalid_argument("Invalid or repeated outgroup query");
            requested[g] = true;
        }
        std::vector<uint32_t> result(reps.size(), UINT32_MAX);
        if (queries.empty() || reps.size() < 2) return result;
        const auto& data = prepared_->data;
        std::vector<uint32_t> group(names.size(), UINT32_MAX);
        for (uint32_t h = 0; h < reps.size(); ++h) {
            if (group[reps[h]] != UINT32_MAX) throw std::invalid_argument("Repeated representative");
            group[reps[h]] = h;
        }
        #pragma omp parallel num_threads(threads)
        {
            std::vector<uint32_t> counts(reps.size());
            #pragma omp for schedule(dynamic, 1)
            for (size_t q = 0; q < queries.size(); ++q) {
                const uint32_t g = queries[q], id = reps[g];
                // With few representatives a direct packed comparison per
                // representative avoids probing a posting list in each bin.
                if (reps.size() * sizeof(uint16_t) <= 64) {
                    for (size_t h = 0; h < reps.size(); ++h) counts[h] = data.common(id, reps[h]);
                } else {
                    std::fill(counts.begin(), counts.end(), 0);
                    const uint16_t* keys = data.postingRanks(id);
                    for (uint32_t b = 0; b < bins_; ++b) {
                        const auto hits = prepared_->index.binView(b).posting(keys[b]);
                        for (size_t k = 0; k < hits.size; ++k) {
                            const uint32_t h = group[hits.data[k]];
                            if (h != UINT32_MAX) ++counts[h];
                        }
                    }
                }
                double best = std::numeric_limits<double>::infinity();
                for (size_t h = 0; h < reps.size(); ++h) if (h != g) {
                    const double d = distances_[counts[h]];
                    if (d < best) { best = d; result[g] = reps[h]; }
                }
            }
        }
        return result;
    }
    void release_index(int threads) {
        if (threads <= 0) throw std::invalid_argument("invalid thread count");
        if (!prepared_) return;
        packed_ = std::move(prepared_->data).takeSignatures();
        prepared_.reset(); // no index/NUMA copies carried into placement
    }
    void matrix(const std::string& path, const std::vector<uint32_t>& ids, int threads) {
        if (threads <= 0) throw std::invalid_argument("invalid thread count");
        check(ids);
        const size_t n = ids.size();
        write_lower_phylip(path, n, [&](size_t i) -> const std::string& { return names[ids[i]]; },
                           [&](size_t i, size_t j) { return distance(ids[i], ids[j]); }, threads);
    }
};

}  // namespace rabbit_tree
