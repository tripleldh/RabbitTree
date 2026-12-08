#pragma once

namespace rabbit_tree {

namespace detail {
// Sorted distinct candidate keys, bucketed by the same partition of the hash
// range as the flank sketches. Candidates are bin minima of some member, so
// they sit at the low end of their bin: a 16-bit table holding the position
// of each bin's largest candidate rejects nearly every window of a genome
// from a table that stays in the L2 cache, before any key is compared.
class FlankKeyIndex {
    std::vector<uint64_t> keys_;
    std::vector<uint32_t> first_;
    std::vector<uint16_t> rank_;
    size_t bins_ = 0;
public:
    static constexpr size_t npos = SIZE_MAX;
    void reset(const std::vector<uint64_t>& keys, uint32_t bins) {
        if (!bins) throw std::invalid_argument("Core key index requires bins");
        if (keys.size() >= UINT32_MAX) throw std::length_error("Too many core candidates");
        keys_ = keys; bins_ = bins;
        first_.assign(size_t(bins) + 1, 0); rank_.assign(bins, 0);
        for (size_t i = 0; i < keys_.size(); ++i) {
            if (i && keys_[i - 1] >= keys_[i]) throw std::invalid_argument("Core candidates must be sorted and distinct");
            const auto at = FlankSketch::slot(keys_[i], bins_);
            ++first_[at.bin + 1]; rank_[at.bin] = at.rank;
        }
        for (size_t bin = 0; bin < bins_; ++bin) first_[bin + 1] += first_[bin];
    }
    size_t size() const { return keys_.size(); }
    // Position of `key` among the candidates, or npos.
    size_t find(uint64_t key) const {
        const auto at = FlankSketch::slot(key, bins_);
        if (at.rank > rank_[at.bin]) return npos;
        const uint64_t* begin = keys_.data() + first_[at.bin];
        const uint64_t* end = keys_.data() + first_[at.bin + 1];
        if (end - begin > 8) {
            const uint64_t* hit = std::lower_bound(begin, end, key);
            return hit != end && *hit == key ? size_t(hit - keys_.data()) : npos;
        }
        for (const uint64_t* p = begin; p != end && *p <= key; ++p)
            if (*p == key) return size_t(p - keys_.data());
        return npos;
    }
};
}  // namespace detail

// Candidates come from the flank sketches. Each component uses the same
// unique loci in every member, recovered by exact flank lookup in FASTA.
//
// A locus of the core occurs exactly once in every member, so it occurs once
// in the first one: that member is scanned against the candidate union, and
// every other member only against what survived. Each member is read once;
// its payloads are kept for the surviving candidates and narrowed in batches,
// so memory follows the core, not N * union. Components and their members
// are OpenMP tasks: small components run side by side, large ones spread.
class CoreFlanks {
    std::vector<std::vector<uint64_t>> bases_;
    uint64_t usable_groups_ = 0, total_columns_ = 0;

    template<class Visitor>
    static void scan(const SketchInfo& input, unsigned arm, uint64_t seed, Visitor&& visit) {
        FastaReader::Lease lease; // the reader this thread keeps from input to input
        FastaReader& reader = lease.reader();
        if (!reader.open(input.fileName)) throw std::runtime_error("Cannot read core-locus input " + input.fileName);
        int length;
        uint64_t total = 0;
        while ((length = reader.next()) >= 0) {
            FlankSketch::visit_windows(reader.bases(), length, arm, seed, visit);
            total += length;
        }
        if (length < -1 || total != input.totalSeqLength)
            throw std::runtime_error("Invalid or changed core-locus input " + input.fileName);
    }

    // Payloads of the indexed candidates in one member; `seen` counts copies (0, 1, many).
    static void recover(const SketchInfo& input, unsigned arm, uint64_t seed, const detail::FlankKeyIndex& index,
                        std::vector<uint64_t>& row, std::vector<uint8_t>& seen) {
        row.assign(index.size(), 0);
        seen.assign(index.size(), 0);
        scan(input, arm, seed, [&](uint64_t key, uint64_t middle) {
            const size_t at = index.find(key);
            if (at == detail::FlankKeyIndex::npos) return;
            row[at] = middle;
            seen[at] = seen[at] ? 2 : 1;
        });
    }

    // Sorted distinct union of the members' sketch keys.
    static std::vector<uint64_t> candidates(const std::vector<const FlankSketch*>& sketches) {
        std::vector<uint64_t> keys;
        const size_t bins = sketches[0]->keys.size();
        bool binned = bins > 0;
        for (auto* sketch : sketches) binned = binned && sketch->keys.size() == bins;
        if (binned) {
            // Sketch entry i holds a key of bin i: a range of bins is a range of keys.
            const size_t step = std::max<size_t>(1, 4096 / sketches.size()), chunks = (bins + step - 1) / step;
            std::vector<std::vector<uint64_t>> parts(chunks);
            std::atomic<bool> valid{true};
            #pragma omp taskloop grainsize(64) shared(parts, valid, sketches) if(chunks * sketches.size() > 4096)
            for (size_t chunk = 0; chunk < chunks; ++chunk) {
                auto& part = parts[chunk];
                const size_t begin = chunk * step, end = std::min(bins, begin + step);
                for (auto* sketch : sketches)
                    for (size_t bin = begin; bin < end; ++bin) {
                        const uint64_t key = sketch->keys[bin];
                        if (key == UINT64_MAX) continue;
                        if (FlankSketch::slot(key, bins).bin != bin) valid.store(false, std::memory_order_relaxed);
                        part.push_back(key);
                    }
                std::sort(part.begin(), part.end());
                part.erase(std::unique(part.begin(), part.end()), part.end());
            }
            if (valid) {
                size_t total = 0;
                for (auto& part : parts) total += part.size();
                keys.reserve(total);
                for (auto& part : parts) keys.insert(keys.end(), part.begin(), part.end());
                return keys;
            }
        }
        for (auto* sketch : sketches)
            for (auto key : sketch->keys)
                if (key != UINT64_MAX) keys.push_back(key);
        std::sort(keys.begin(), keys.end());
        keys.erase(std::unique(keys.begin(), keys.end()), keys.end());
        return keys;
    }

    // Returns the number of core columns of one component (0: no usable core).
    size_t component(const std::vector<uint32_t>& members, const std::vector<const FlankSketch*>& sketches,
                     const std::vector<SketchInfo>& inputs, unsigned arm, uint64_t seed, uint32_t budget,
                     uint32_t minimum, std::vector<std::exception_ptr>& errors) {
        static thread_local std::vector<uint8_t> seen;
        const size_t count = members.size(), batch = 128;
        std::vector<uint64_t> keys = candidates(sketches);
        if (keys.size() < minimum) return 0;
        detail::FlankKeyIndex index;
        std::vector<std::vector<uint64_t>> rows(count);
        auto narrow = [&](const std::vector<uint8_t>& keep, size_t processed) {
            const size_t kept = size_t(std::count(keep.begin(), keep.end(), uint8_t(1)));
            if (kept == keys.size()) return;
            auto compact = [&](std::vector<uint64_t>& values) {
                std::vector<uint64_t> next; next.reserve(kept);
                for (size_t k = 0; k < keep.size(); ++k) if (keep[k]) next.push_back(values[k]);
                values.swap(next);
            };
            compact(keys);
            #pragma omp taskloop grainsize(4) shared(rows, compact) if(processed > 8)
            for (size_t j = 0; j < processed; ++j) compact(rows[j]);
        };
        try {
            index.reset(keys, budget);
            recover(inputs[members[0]], arm, seed, index, rows[0], seen);
            std::vector<uint8_t> keep(keys.size());
            for (size_t k = 0; k < keep.size(); ++k) keep[k] = seen[k] == 1;
            narrow(keep, 1);
        } catch (...) { errors[members[0]] = std::current_exception(); return 0; }
        for (size_t begin = 1; begin < count && keys.size() >= minimum; begin += batch) {
            const size_t end = std::min(count, begin + batch);
            index.reset(keys, budget);
            auto lost = std::make_unique<std::atomic<uint8_t>[]>(keys.size());
            for (size_t k = 0; k < keys.size(); ++k) lost[k].store(0, std::memory_order_relaxed);
            std::atomic<bool> failed{false};
            #pragma omp taskloop grainsize(1) shared(rows, index, lost, failed, members, inputs, errors)
            for (size_t j = begin; j < end; ++j) {
                try {
                    recover(inputs[members[j]], arm, seed, index, rows[j], seen);
                    for (size_t k = 0; k < rows[j].size(); ++k)
                        if (seen[k] != 1) lost[k].store(1, std::memory_order_relaxed);
                } catch (...) { errors[members[j]] = std::current_exception(); failed = true; }
            }
            if (failed) return 0;
            std::vector<uint8_t> keep(keys.size());
            for (size_t k = 0; k < keep.size(); ++k) keep[k] = !lost[k].load(std::memory_order_relaxed);
            narrow(keep, end);
        }
        if (keys.size() < minimum) return 0;
        const size_t columns = std::min<size_t>(keys.size(), budget);
        for (size_t j = 0; j < count; ++j)
            bases_[members[j]].assign(rows[j].begin(), rows[j].begin() + columns);
        return columns;
    }

    static FlankSketch sketch(const SketchInfo& input, unsigned arm, uint64_t seed, uint32_t bins) {
        static thread_local std::vector<uint8_t> repeated;
        static thread_local std::vector<uint16_t> ranks;
        FlankSketch result;
        result.reset(bins);
        repeated.assign(bins, 0);
        ranks.assign(bins, UINT16_MAX);
        FastaReader::Lease lease;
        FastaReader& reader = lease.reader();
        if (!reader.open(input.fileName)) throw std::runtime_error("Cannot open " + input.fileName);
        int length;
        uint64_t total = 0;
        while ((length = reader.next()) >= 0) {
            result.add_contig(reader.bases(), length, arm, seed, repeated, ranks);
            total += length;
        }
        reader.close();
        if (length < -1 || total != input.totalSeqLength)
            throw std::runtime_error("Invalid or changed FASTA " + input.fileName);
        result.finish(repeated);
        return result;
    }

    // `source`: existing sketches of every member. Without it the sketches
    // are made here, one component at a time, and only those of components
    // without a usable core are handed back through `retained`.
    void run(const std::vector<FlankSketch>* source, std::vector<FlankSketch>* retained,
             const std::vector<SketchInfo>& inputs, const std::vector<uint32_t>& groups, unsigned arm,
             uint64_t seed, uint32_t budget, uint32_t minimum, int threads) {
        bases_.assign(inputs.size(), {});
        usable_groups_ = 0;
        total_columns_ = 0;
        std::vector<std::vector<uint32_t>> components(inputs.size());
        for (uint32_t i = 0; i < groups.size(); ++i) components[groups[i]].push_back(i);
        std::vector<uint32_t> small, large;
        for (uint32_t c = 0; c < components.size(); ++c)
            if (components[c].size() >= 2) (components[c].size() < 32 ? small : large).push_back(c);
        std::vector<std::exception_ptr> errors(inputs.size());
        std::atomic<uint64_t> usable{0}, columns{0};
        auto process = [&](uint32_t c) {
            const auto& members = components[c];
            std::vector<FlankSketch> made;
            std::vector<const FlankSketch*> sketches(members.size());
            std::atomic<bool> failed{false};
            if (source) for (size_t j = 0; j < members.size(); ++j) sketches[j] = &(*source)[members[j]];
            else {
                made.resize(members.size());
                #pragma omp taskloop grainsize(1) shared(made, members, inputs, errors, failed)
                for (size_t j = 0; j < members.size(); ++j) {
                    try { made[j] = sketch(inputs[members[j]], arm, seed, budget); }
                    catch (...) { errors[members[j]] = std::current_exception(); failed = true; }
                }
                for (size_t j = 0; j < members.size(); ++j) sketches[j] = &made[j];
            }
            size_t width = 0;
            if (!failed) {
                try { width = component(members, sketches, inputs, arm, seed, budget, minimum, errors); }
                catch (...) { errors[members[0]] = std::current_exception(); }
            }
            if (width) { usable.fetch_add(1); columns.fetch_add(width); }
            else if (retained) for (size_t j = 0; j < members.size(); ++j) (*retained)[members[j]] = std::move(made[j]);
        };
        // A waiting task only runs its own children, so at most one small
        // component per thread is open at a time. Large components follow one
        // by one, each spread over every thread that has run out of small
        // ones: the sketches held at any moment stay a small part of the input.
        #pragma omp parallel num_threads(threads)
        #pragma omp single
        {
            for (uint32_t c : small) {
                #pragma omp task firstprivate(c) shared(process)
                process(c);
            }
            for (uint32_t c : large) process(c);
        }
        for (const auto& error : errors) if (error) std::rethrow_exception(error);
        usable_groups_ = usable;
        total_columns_ = columns;
    }
public:
    void build(const std::vector<FlankSketch>& source, const std::vector<SketchInfo>& inputs,
               const std::vector<uint32_t>& groups, unsigned arm, uint64_t seed,
               uint32_t budget, uint32_t minimum, int threads) {
        run(&source, nullptr, inputs, groups, arm, seed, budget, minimum, threads);
    }
    // Sketches every member of a component of two or more, builds the cores, and leaves in
    // `sketches` (one entry per input) only the sketches of components without a usable core.
    void build(std::vector<FlankSketch>& sketches, const std::vector<SketchInfo>& inputs,
               const std::vector<uint32_t>& groups, unsigned arm, uint64_t seed,
               uint32_t budget, uint32_t minimum, int threads, bool make_sketches) {
        if (!make_sketches) return build(sketches, inputs, groups, arm, seed, budget, minimum, threads);
        sketches.assign(inputs.size(), {});
        run(nullptr, &sketches, inputs, groups, arm, seed, budget, minimum, threads);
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
    const std::vector<uint64_t>& row(uint32_t member) const { return bases_.at(member); }
    uint64_t groups() const { return usable_groups_; }
    uint64_t windows() const { return total_columns_; }
};

}  // namespace rabbit_tree
