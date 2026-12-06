#pragma once

#include <unordered_map>

namespace rabbit_tree {

namespace detail {
// FlankSketch partitions the full hash range into bins. Any retained candidate
// is at most its bin's largest candidate, so this small sequentially allocated
// table can reject most windows before a random unordered_map lookup. It is
// only a conservative filter: key zero may pass an empty bin and still must
// undergo the exact lookup below.
class FlankKeyUpperBounds {
    std::vector<uint64_t> maxima_;
public:
    void reset(const std::vector<uint64_t>& keys, uint32_t bins) {
        if (!bins) throw std::invalid_argument("Core hash filter requires bins");
        maxima_.assign(bins, 0);
        for (auto key : keys) {
            const size_t bin = size_t((static_cast<unsigned __int128>(key) * bins) >> 64);
            maxima_[bin] = std::max(maxima_[bin], key);
        }
    }
    bool allows(uint64_t key) const {
        if (maxima_.empty()) return false;
        const size_t bin = size_t((static_cast<unsigned __int128>(key) * maxima_.size()) >> 64);
        return key <= maxima_[bin];
    }
};
}  // namespace detail

// Candidates come from the existing flank sketches. Each component uses the
// same unique loci in every member, recovered by exact flank lookup in FASTA.
// Intersection is processed in batches so memory does not grow as N * union.
class CoreFlanks {
    struct Component {
        std::vector<uint32_t> members;
        std::vector<uint64_t> keys;
        std::unordered_map<uint64_t, size_t> lookup;
        detail::FlankKeyUpperBounds upper_bounds;

        void index(uint32_t budget) {
            upper_bounds.reset(keys, budget);
            lookup.clear();
            lookup.reserve(keys.size());
            for (size_t i = 0; i < keys.size(); ++i) lookup.emplace(keys[i], i);
        }
        auto find(uint64_t key) const {
            return upper_bounds.allows(key) ? lookup.find(key) : lookup.end();
        }
    };
    std::vector<std::vector<uint64_t>> bases_;
    uint64_t usable_groups_ = 0, total_columns_ = 0;

    template<class Visitor>
    static void scan(const SketchInfo& input, unsigned arm, uint64_t seed, Visitor&& visit) {
        gzFile file = gzopen(input.fileName.c_str(), "r");
        if (!file) throw std::runtime_error("Cannot read core-locus input " + input.fileName);
        kseq_t* seq = kseq_init(file);
        int length;
        uint64_t total = 0;
        try {
            while ((length = kseq_read(seq)) >= 0) {
                FlankSketch::visit_windows(seq->seq.s, length, arm, seed, visit);
                total += length;
            }
            if (length < -1 || total != input.totalSeqLength)
                throw std::runtime_error("Invalid or changed core-locus input " + input.fileName);
        } catch (...) {
            kseq_destroy(seq);
            gzclose(file);
            throw;
        }
        kseq_destroy(seq);
        gzclose(file);
    }
public:
    void build(const std::vector<FlankSketch>& source, const std::vector<SketchInfo>& inputs,
               const std::vector<uint32_t>& groups, unsigned arm, uint64_t seed,
               uint32_t budget, uint32_t minimum, int threads) {
        bases_.clear();
        usable_groups_ = 0;
        total_columns_ = 0;
        std::vector<Component> components(inputs.size());
        for (uint32_t i = 0; i < groups.size(); ++i) components[groups[i]].members.push_back(i);
        std::vector<std::exception_ptr> errors(inputs.size());
        bases_.resize(inputs.size());
        for (auto& component : components) {
            if (component.members.size() < 2) continue;
            for (auto member : component.members)
                for (auto key : source[member].keys)
                    if (key != UINT64_MAX) component.keys.push_back(key);
            std::sort(component.keys.begin(), component.keys.end());
            component.keys.erase(std::unique(component.keys.begin(), component.keys.end()), component.keys.end());
            const size_t batch = std::max<size_t>(32, threads);
            for (size_t begin = 0; begin < component.members.size() && component.keys.size() >= minimum; begin += batch) {
                component.index(budget);
                const size_t end = std::min(begin + batch, component.members.size());
                const int workers = int(std::min<size_t>(threads, end - begin));
                const auto& lookup = component.lookup;
                auto counts = std::make_unique<std::atomic<uint32_t>[]>(component.keys.size());
                for (size_t k = 0; k < component.keys.size(); ++k) counts[k] = 0;
                #pragma omp parallel num_threads(workers)
                {
                    std::vector<uint8_t> seen(component.keys.size());
                    #pragma omp for schedule(dynamic)
                    for (size_t offset = begin; offset < end; ++offset) {
                        const auto member = component.members[offset];
                        std::fill(seen.begin(), seen.end(), 0);
                        try {
                            scan(inputs[member], arm, seed, [&](uint64_t key, uint64_t) {
                                auto at = component.find(key);
                                if (at != lookup.end()) seen[at->second] = seen[at->second] ? 2 : 1;
                            });
                            for (size_t k = 0; k < seen.size(); ++k)
                                if (seen[k] == 1) counts[k].fetch_add(1, std::memory_order_relaxed);
                        } catch (...) { errors[member] = std::current_exception(); }
                    }
                }
                for (size_t offset = begin; offset < end; ++offset)
                    if (errors[component.members[offset]]) std::rethrow_exception(errors[component.members[offset]]);
                size_t keep = 0;
                for (size_t k = 0; k < component.keys.size(); ++k)
                    if (counts[k] == end - begin) component.keys[keep++] = component.keys[k];
                component.keys.resize(keep);
            }
            if (component.keys.size() < minimum) {
                component.keys.clear();
                component.lookup.clear();
                component.upper_bounds = detail::FlankKeyUpperBounds{};
                continue;
            }
            if (component.keys.size() > budget) component.keys.resize(budget);
            component.index(budget);
            ++usable_groups_;
            total_columns_ += component.keys.size();
        }
        #pragma omp parallel for num_threads(threads) schedule(dynamic)
        for (size_t member = 0; member < inputs.size(); ++member) {
            const auto& component = components[groups[member]];
            if (component.keys.empty()) continue;
            auto& row = bases_[member];
            row.resize(component.keys.size());
            std::vector<uint8_t> seen(row.size());
            try {
                scan(inputs[member], arm, seed, [&](uint64_t key, uint64_t middle) {
                    auto at = component.find(key);
                    if (at != component.lookup.end()) {
                        const auto k = at->second;
                        row[k] = middle;
                        seen[k] = seen[k] ? 2 : 1;
                    }
                });
                if (!std::all_of(seen.begin(), seen.end(), [](auto value) { return value == 1; }))
                    throw std::runtime_error("Core locus changed between FASTA passes");
            } catch (...) { errors[member] = std::current_exception(); }
        }
        for (const auto& error : errors) if (error) std::rethrow_exception(error);
    }

    FlankSketch::Counts compare(uint32_t a, uint32_t b) const {
        FlankSketch::Counts result;
        if (bases_.empty()) return result;
        result.shared = bases_[a].size();
        for (size_t k = 0; k < result.shared; ++k) {
            const uint64_t x = bases_[a][k] ^ bases_[b][k];
            result.differences += __builtin_popcountll((x | (x >> 1)) & UINT64_C(0x5555555555555555));
        }
        return result;
    }
    uint64_t groups() const { return usable_groups_; }
    uint64_t windows() const { return total_columns_; }
};

}  // namespace rabbit_tree
