#pragma once

#include <map>
#include "bindash_index.h"
#include "bindash_mst.h"
#include "bindash_components.h"
#include "flank_sketch.h"
#include "UnionFind.h"
#include "kseq.h"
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

KSEQ_INIT(gzFile, gzread)
#include "core_flanks.h"

namespace rabbit_tree {
class SketchStore {
protected:
    uint32_t bins_, groups_, words_;
    int k_;
    uint64_t seed_;
    std::vector<SketchInfo> metadata_;
    std::vector<uint64_t> packed_;
    std::vector<double> distances_;
    std::unique_ptr<rabbit_bindash::Prepared> prepared_;
    std::vector<rabbit_tree::FlankSketch> flanks_;
    std::unique_ptr<CoreFlanks> core_;
    uint32_t flank_bins_ = 0;
    std::vector<uint32_t> flank_components_;
    double flank_threshold_ = 0;
    uint32_t min_shared_ = 0;
    bool custom_lookup_ = false;
    mutable std::atomic<uint64_t> eligible_{0}, refined_{0}, shared_windows_{0};
    uint64_t pair_evaluations_ = 0;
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
        const double mash = distances_[Sketch::BinDash::countSameBits(row(i), row(j), groups_, 16)];
        if (flanks_.empty() || i == j || mash > flank_threshold_ ||
            flank_components_[i] != flank_components_[j]) return mash;
        eligible_.fetch_add(1, std::memory_order_relaxed);
        auto counts = core_ ? core_->compare(i, j) : FlankSketch::Counts{};
        if (counts.shared < min_shared_) counts = flanks_[i].compare(flanks_[j]);
        if (counts.shared < min_shared_) return mash;
        const double fraction = double(counts.differences) / (counts.shared * rabbit_tree::FlankSketch::middle_bases);
        if (fraction >= 0.75) return mash;
        refined_.fetch_add(1, std::memory_order_relaxed);
        shared_windows_.fetch_add(counts.shared, std::memory_order_relaxed);
        return counts.differences ? std::min(1.0, -0.75 * std::log1p(-4.0 * fraction / 3.0)) : 0.0;
    }
    std::vector<std::string> names;
    double sketch_seconds = 0, index_seconds = 0, grouping_seconds = 0;
    std::string grouping_log;
    SketchStore(uint32_t bins, int k, uint64_t seed)
        : bins_(bins), groups_(bins / 64), words_(groups_ * 16), k_(k), seed_(seed), distances_(bins + 1) {
        if (!bins || bins % 64 || k <= 0 || k > 32) throw std::invalid_argument("invalid bins/k");
        const double p = std::ldexp(1.0, -16);
        for (uint32_t m = 0; m <= bins; ++m) {
            const double j = std::clamp((double(m) / bins - p) / (1.0 - p), 0.0, 1.0);
            distances_[m] = j >= 1 ? 0 : j <= 0 ? 1 : std::clamp(-std::log(2*j/(1+j)) / k, 0.0, 1.0);
        }
    }
    void set_distance_lookup(const std::vector<double>& lookup) {
        // One immutable lookup drives matrix construction, farthest selection,
        // and query-to-backbone distances. Configure before consuming distances
        // so an existing farthest cache can never mix two distance models.
        if (pair_evaluations_ != 0 || !flanks_.empty())
            throw std::runtime_error("Distance model must be set before distance evaluation");
        if (lookup.size() != size_t(bins_) + 1 || lookup.back() != 0)
            throw std::invalid_argument("Invalid distance lookup shape/identity");
        for (size_t i = 0; i < lookup.size(); ++i)
            if (!std::isfinite(lookup[i]) || lookup[i] < 0 || lookup[i] > 1 ||
                (i && lookup[i] > lookup[i-1]))
                throw std::invalid_argument("Distance lookup must be finite, bounded and nonincreasing");
        distances_ = lookup;
        custom_lookup_ = true;
        // Prepared::data retains the original Mash LUT for fixed-threshold
        // component grouping; this selection rule is deliberately unchanged.
    }
    void build(const std::vector<std::string>& paths, const std::vector<std::string>& labels,
               int threads, bool indexed) {
        if (threads <= 0 || paths.empty() || paths.size() != labels.size() || paths.size() > INT_MAX)
            throw std::invalid_argument("invalid build input");
        if (!names.empty()) throw std::runtime_error("Store can only be built once");
        names = labels;
        metadata_.resize(paths.size());
        for (size_t i = 0; i < paths.size(); ++i) {
            metadata_[i].id = int(i); metadata_[i].kmerSize = k_;
            metadata_[i].sketchSize = bins_; metadata_[i].fileName = paths[i];
        }
        std::unique_ptr<rabbit_bindash::Builder> builder;
        if (indexed) builder.reset(new rabbit_bindash::Builder(bins_, threads));
        else packed_.resize(paths.size() * words_);
        std::vector<std::exception_ptr> errors(paths.size());
        const double started = omp_get_wtime();
        #pragma omp parallel num_threads(threads)
        {
            Sketch::BinDash scratch(groups_, k_, 16, seed_);
            std::vector<uint16_t> values(bins_);
            #pragma omp for schedule(dynamic)
            for (size_t i = 0; i < paths.size(); ++i) {
                gzFile file = nullptr;
                kseq_t* seq = nullptr;
                try {
                    auto& sketch = indexed ? builder->scratch(k_, seed_) : scratch;
                    if (!indexed) sketch.reset();
                    file = gzopen(paths[i].c_str(), "r");
                    if (!file) throw std::runtime_error("cannot open " + paths[i]);
                    seq = kseq_init(file);
                    int length;
                    uint64_t total = 0;
                    while ((length = kseq_read(seq)) >= 0) {
                        sketch.update(seq->seq.s, uint64_t(length)); total += length;
                    }
                    if (length < -1 || !total) throw std::runtime_error("invalid/empty FASTA " + paths[i]);
                    metadata_[i].totalSeqLength = total;
                    if (indexed) builder->finishSketch(sketch, uint32_t(i));
                    else sketch.finishInto(values.data(), packed_.data() + i * words_);
                } catch (...) { errors[i] = std::current_exception(); }
                if (seq) kseq_destroy(seq);
                if (file) gzclose(file);
            }
        }
        for (const auto& error : errors) if (error) std::rethrow_exception(error);
        sketch_seconds = omp_get_wtime() - started; // includes streaming posting emission
        if (indexed) {
            const double compact = omp_get_wtime();
            prepared_ = builder->finish(metadata_, threads);
            index_seconds = omp_get_wtime() - compact;
        }
        ready_ = true;
    }
    std::vector<uint32_t> components(double threshold, int threads, const std::string& method, bool profile) {
        if (threads <= 0 || !std::isfinite(threshold) || threshold < 0 || threshold > 1)
            throw std::invalid_argument("invalid threshold/thread count");
        if (!ready_) throw std::runtime_error("Store has not completed building");
        if (!prepared_) throw std::runtime_error("index required for components");
        const double started = omp_get_wtime();
        if (method == "components" || method == "components-basic") {
            rabbit_bindash::ComponentStats stats;
            auto labels = rabbit_bindash::connectedComponents(*prepared_, threads, threshold, &stats, profile, method != "components-basic");
            grouping_seconds = omp_get_wtime() - started;
            std::ostringstream log;
            log << "-----BinDash direct threshold components: vertices=" << names.size()
                << " unique=" << stats.unique << " cutoff=" << threshold
                << " posting_visits=" << stats.posting_visits << " candidates=" << stats.candidates
                << " native_comparisons=" << stats.comparisons << " connected_skips=" << stats.connected_skips
                << " verified_edges=" << stats.verified_edges << " unions=" << stats.unions
                << " counted_queries=" << stats.counted_queries << " packed_groups=" << stats.packed_groups
                << " coarse_bits=" << stats.coarse_bits << " coarse_rejections=" << stats.coarse_rejections
                << " accelerator_bytes=" << stats.accelerator_bytes << " accelerator_seconds=" << stats.accelerator_seconds
                << " duplicate_seconds=" << stats.duplicate_seconds << " search_seconds=" << stats.search_seconds
                << " canonicalize_seconds=" << stats.canonicalize_seconds
                << " lookup_worker_seconds=" << stats.lookup_worker_seconds
                << " order_worker_seconds=" << stats.order_worker_seconds
                << " scan_worker_seconds=" << stats.scan_worker_seconds
                << " verification_worker_seconds=" << stats.verification_worker_seconds
                << " seconds=" << grouping_seconds << '\n';
            grouping_log = log.str(); std::cerr << grouping_log;
            return labels;
        }
        if (method != "mst") throw std::invalid_argument("unknown grouping method");
        std::ostringstream log;
        auto* old = std::cerr.rdbuf(log.rdbuf());
        std::vector<EdgeInfo> edges;
        try { edges = compute_bindash_mst(metadata_, threads, prepared_.get(), threshold); }
        catch (...) { std::cerr.rdbuf(old); throw; }
        std::cerr.rdbuf(old);
        grouping_log = log.str(); std::cerr << grouping_log;
        UnionFind uf(int(names.size()));
        for (const auto& e : edges) uf.merge(e.preNode, e.sufNode);
        std::vector<uint32_t> roots(names.size(), UINT32_MAX), labels(names.size());
        uint32_t count = 0;
        // Canonicalize component IDs by first input member, like scipy.csgraph.
        for (uint32_t i = 0; i < names.size(); ++i) {
            const auto root = uf.find(int(i));
            if (roots[root] == UINT32_MAX) roots[root] = count++;
            labels[i] = roots[root];
        }
        uf.clear(); grouping_seconds = omp_get_wtime() - started;
        return labels;
    }
    void build_flanks(const std::vector<uint32_t>& components, double threshold, int threads,
                      bool shared_core = false) {
        if (!ready_ || !flanks_.empty() || pair_evaluations_ || custom_lookup_)
            throw std::runtime_error("Flank sketches require an unused BinDash distance store");
        if (threads <= 0 || components.size() != names.size() || !std::isfinite(threshold) ||
            threshold < 0 || threshold > 1)
            throw std::invalid_argument("Invalid flank grouping, threshold or threads");
        std::vector<size_t> sizes(names.size());
        for (auto id : components) {
            if (id >= sizes.size()) throw std::invalid_argument("Invalid component ID");
            ++sizes[id];
        }
        std::vector<rabbit_tree::FlankSketch> sketches(names.size());
        std::vector<std::exception_ptr> errors(names.size());
        if (shared_core && bins_ > UINT32_MAX / 4) throw std::invalid_argument("Flank budget overflows");
        const uint32_t budget = shared_core ? 4 * bins_ : bins_;
        #pragma omp parallel for num_threads(threads) schedule(dynamic)
        for (size_t i = 0; i < names.size(); ++i) {
            if (sizes[components[i]] == 1) continue;
            gzFile file = nullptr;
            kseq_t* seq = nullptr;
            try {
                auto& sketch = sketches[i];
                sketch.reset(budget);
                std::vector<uint8_t> repeated(budget);
                const auto& path = metadata_[i].fileName;
                file = gzopen(path.c_str(), "r");
                if (!file) throw std::runtime_error("Cannot open " + path);
                seq = kseq_init(file);
                int length;
                uint64_t total = 0;
                while ((length = kseq_read(seq)) >= 0) {
                    sketch.add_contig(seq->seq.s, length, (k_ + 1) / 2, seed_, repeated);
                    total += length;
                }
                if (length < -1 || total != metadata_[i].totalSeqLength)
                    throw std::runtime_error("Invalid or changed FASTA " + path);
                sketch.finish(repeated);
            } catch (...) { errors[i] = std::current_exception(); }
            if (seq) kseq_destroy(seq);
            if (file) gzclose(file);
        }
        for (const auto& error : errors) if (error) std::rethrow_exception(error);
        const uint32_t minimum = uint32_t(std::ceil(std::sqrt(double(budget))));
        std::unique_ptr<CoreFlanks> core;
        if (shared_core) {
            core = std::make_unique<CoreFlanks>();
            core->build(sketches, metadata_, components, (k_ + 1) / 2, seed_, budget, minimum, threads);
        }
        flank_components_ = components;
        min_shared_ = minimum;
        flank_bins_ = budget;
        flank_threshold_ = threshold;
        flanks_ = std::move(sketches);
        core_ = std::move(core);
    }
    std::map<std::string, uint64_t> flank_stats() const {
        std::map<std::string, uint64_t> stats;
        stats["samples_sketched"] = std::count_if(flanks_.begin(), flanks_.end(),
            [](const rabbit_tree::FlankSketch& s) { return !s.keys.empty(); });
        stats["arm_bases"] = (k_ + 1) / 2;
        stats["middle_bases"] = uint32_t(rabbit_tree::FlankSketch::middle_bases);
        stats["bins"] = flank_bins_;
        stats["core_components"] = core_ ? core_->groups() : 0;
        stats["core_windows"] = core_ ? core_->windows() : 0;
        stats["minimum_shared_windows"] = min_shared_;
        stats["eligible_pair_evaluations"] = eligible_.load();
        stats["refined_pair_evaluations"] = refined_.load();
        stats["fallback_eligible_evaluations"] = eligible_.load() - refined_.load();
        stats["total_windows_in_refined_pairs"] = shared_windows_.load();
        return stats;
    }
    void release_index(int threads) {
        if (threads <= 0) throw std::invalid_argument("invalid thread count");
        if (!prepared_) return;
        packed_.resize(names.size() * words_);
        #pragma omp parallel for num_threads(threads) schedule(static)
        for (size_t i = 0; i < names.size(); ++i)
            std::copy_n(prepared_->data.signatures(uint32_t(i)), words_, packed_.data() + i * words_);
        prepared_.reset(); // no index/NUMA copies carried into placement
    }
    void matrix(const std::string& path, const std::vector<uint32_t>& ids, int threads) {
        if (threads <= 0) throw std::invalid_argument("invalid thread count");
        check(ids);
        std::ofstream output(path);
        if (!output) throw std::runtime_error("cannot create PHYLIP matrix");
        output << ids.size() << '\n' << std::setprecision(17);
        const size_t batch = 128, n = ids.size();
        std::vector<double> buffer(batch * n);
        for (size_t begin = 0; begin < n; begin += batch) {
            const size_t end = std::min(n, begin + batch);
            #pragma omp parallel for num_threads(threads) schedule(dynamic)
            for (size_t i = begin; i < end; ++i)
                for (size_t j = 0; j < i; ++j) buffer[(i-begin)*n+j] = distance(ids[i], ids[j]);
            for (size_t i = begin; i < end; ++i) {
                output << names[ids[i]];
                for (size_t j = 0; j < i; ++j) output << '\t' << buffer[(i-begin)*n+j];
                output << '\n';
            }
        }
        if (!output) throw std::runtime_error("PHYLIP matrix write failed");
        pair_evaluations_ += n * (n-1) / 2;
    }
    void save_packed(const std::string& path) const {
        if (!ready_) throw std::runtime_error("Store has not completed building");
        std::ofstream output(path, std::ios::binary);
        const uint64_t n = names.size();
        output.write(reinterpret_cast<const char*>(&n), sizeof(n));
        for (uint32_t i = 0; i < n; ++i)
            output.write(reinterpret_cast<const char*>(row(i)), words_ * sizeof(uint64_t));
        if (!output) throw std::runtime_error("packed write failed");
    }
    uint64_t pair_evaluations() const { return pair_evaluations_; }
};

}  // namespace rabbit_tree
