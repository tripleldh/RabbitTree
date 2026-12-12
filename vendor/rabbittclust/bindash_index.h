#ifndef RABBIT_BINDASH_INDEX_H
#define RABBIT_BINDASH_INDEX_H

#include "BinDash.h"
#include "numa_locality.h"
#include <atomic>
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
    // In each bin the rank indexes the exact posting containing this sample.
    // The packed signatures retain the actual 16-bit values.
    const uint16_t* postingRanks(uint32_t id) const;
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
    rabbit_numa::Vector<uint16_t> ranks_;
    rabbit_numa::Vector<uint64_t> packed_;
    std::vector<double> distances_;
};

struct Posting {
    const uint32_t* data = nullptr;
    size_t size = 0;
};

// All queries come from this batch. Each bin therefore needs only its
// offsets and IDs once the bijection from observed values to ranks is built.
class Index {
public:
    struct BinView {
        const uint32_t* offsets;
        const uint32_t* ids;
        Posting posting(uint16_t rank) const {
            const uint32_t begin = offsets[rank];
            return {ids + begin, offsets[rank + 1] - begin};
        }
    };
    BinView binView(uint32_t bin) const {
        const auto& b = bins_[bin];
        return {b.offsets.data(), b.ids.data()};
    }
    size_t keys() const { return keys_; }
    size_t bytes() const;
    Index(const Index& source, int node);
private:
    friend class Builder;
    friend struct Prepared;
    Index() = default;
    struct Bin {
        rabbit_numa::Vector<uint32_t> offsets, ids;
        explicit Bin(int node = -1) : offsets(rabbit_numa::Allocator<uint32_t>(node)),
            ids(rabbit_numa::Allocator<uint32_t>(node)) {}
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

struct Prepared {
    Data data;
    Index index;
    std::shared_ptr<const NumaReplicas> numa;
private:
    friend class Builder;
    Prepared(size_t n, uint32_t bins, int k, uint64_t seed)
        : data(n, bins, k, seed), index() {}
};

// The input ordinal is known before scanning. Workers write disjoint rows
// directly. After the producer barrier finish() compacts the bins into CSR.
class Builder {
public:
    Builder(size_t n, uint32_t bins, int k, uint64_t seed);
    void finishSketch(Sketch::BinDash& sketch, uint32_t original_id);
    std::unique_ptr<Prepared> finish(int threads);
private:
    std::unique_ptr<Prepared> result_;
    std::vector<std::atomic<bool>> emitted_;
};
} // namespace rabbit_bindash
#endif
