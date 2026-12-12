#ifndef RABBIT_BINDASH_INDEX_H
#define RABBIT_BINDASH_INDEX_H

#include "BinDash.h"
#include "numa_locality.h"
#include <cstddef>
#include <cstdint>
#include <limits>
#include <utility>
#include <memory>
#include <vector>

namespace rabbit_bindash {

class Builder;
struct Prepared;

// Production BinDash uses 16-bit finalized bins. A bin position is part of
// every key; matching values in different bins must never count as a match.
// No cardinality/length-ratio or frequency-based pruning is valid here.
class Data {
public:
    uint32_t bins = 0, bits = 16;
    int k = 19;
    uint64_t seed = 42;
    size_t size() const { return size_; }
    const uint16_t* row(uint32_t id) const;
    const uint64_t* signatures(uint32_t id) const;
    rabbit_numa::Vector<uint64_t> takeSignatures() && { return std::move(packed_); }
    size_t packedWords() const { return size_t(bins / 64) * bits; }
    uint32_t common(uint32_t a, uint32_t b) const;
    double distance(uint32_t matches) const { return distances_.at(matches); }
    // Native RabbitTClust acceptance is distance <= threshold, not strict <.
    // bins+1 means no possible match. Boundary decisions use the exact LUT,
    // avoiding an inverse transform or an arbitrary floating-point epsilon.
    uint32_t minimumCommon(double threshold) const;
    // Byte-identical query cache and native packed rows, allocated on a node.
    Data(const Data& source, int node);
private:
    friend class Builder;
    friend struct Prepared;
    Data(size_t n, uint32_t bins, int k, uint64_t seed);
    void initializeDistances();
    size_t size_ = 0;
    rabbit_numa::Vector<uint16_t> values_;
    rabbit_numa::Vector<uint64_t> packed_;
    std::vector<double> distances_;
};

struct Posting {
    const uint32_t* data = nullptr;
    size_t size = 0;
};

// Sparse per-bin CSR: sorted 16-bit values, offsets and contiguous IDs. Build
// independently by bin, preserving ID order regardless of worker scheduling.
// No N*N distance matrix or dense bins*65536 persistent lookup table.
class Index {
public:
    // Immutable CSR view for radix lookup. Pointers remain valid
    // for the Index's lifetime; callers cannot mutate or reorder its postings.
    struct BinView {
        const uint16_t* values;
        const size_t* offsets;
        const uint32_t* ids;
        size_t keys;
    };
    Posting lookup(uint32_t bin, uint16_t value) const;
    BinView binView(uint32_t bin) const;
    size_t keys() const { return keys_; }
    size_t bytes() const;
    Index(const Index& source, int node);
private:
    friend class Builder;
    friend struct Prepared;
    Index() = default;
    struct Bin {
        rabbit_numa::Vector<uint16_t> values;
        rabbit_numa::Vector<size_t> offsets;
        rabbit_numa::Vector<uint32_t> ids;
        explicit Bin(int node = -1) : values(rabbit_numa::Allocator<uint16_t>(node)),
            offsets(rabbit_numa::Allocator<size_t>(node)), ids(rabbit_numa::Allocator<uint32_t>(node)) {}
    };
    std::vector<Bin> bins_;
    size_t keys_ = 0;
};

struct NumaReplicas {
    std::vector<rabbit_numa::Node> nodes;
    std::vector<std::unique_ptr<Data>> data;
    std::vector<std::unique_ptr<Index>> index;
    static std::shared_ptr<const NumaReplicas> create(const Data&, const Index&, int threads);
};

// Each posting uses the immutable input ordinal. Shards are compacted into
// sorted per-bin lists once all workers have finished.
struct Prepared {
    Data data;
    Index index;
    std::shared_ptr<const NumaReplicas> numa;
private:
    friend class Builder;
    Prepared(size_t n, uint32_t bins, int k, uint64_t seed)
        : data(n, bins, k, seed), index() {}
};

class Builder {
public:
    Builder(uint32_t bins, int threads);
    ~Builder();
    Builder(const Builder&) = delete;
    Builder& operator=(const Builder&) = delete;
    // One reusable construction object per OS worker, not one per genome.
    // Only the caller's current task may use it; start before reading a genome.
    Sketch::BinDash& scratch(int k, uint64_t seed = 42);
    // Consume the scratch directly into posting shards and flat packed rows.
    void finishSketch(Sketch::BinDash& sketch, uint32_t original_id);
    // Every input ordinal in [0, n) must have been produced exactly once.
    std::unique_ptr<Prepared> finish(size_t n, int threads);
private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};
} // namespace rabbit_bindash
#endif
