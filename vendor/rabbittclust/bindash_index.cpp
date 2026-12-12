#include "bindash_index.h"
#include <algorithm>
#include <atomic>
#include <cmath>
#include <exception>
#include <iostream>
#include <limits>
#include <mutex>
#include <numeric>
#include <stdexcept>
#include <string>
#include <thread>

#include <omp.h>

namespace rabbit_bindash {
namespace {
void require(bool condition, const char* message) {
    if (!condition) throw std::invalid_argument(message);
}
}

Data::Data(size_t n, uint32_t count, int kmer, uint64_t hash_seed)
    : bins(count), k(kmer), seed(hash_seed), size_(n) {
    require(n <= size_t(std::numeric_limits<int>::max()), "Too many BinDash genomes");
    require(bins > 0 && bins % 64 == 0 && bins < UINT32_MAX && k > 0,
            "Invalid flat BinDash parameters");
    initializeDistances();
}

void Data::initializeDistances() {
    distances_.resize(size_t(bins) + 1);
    const double random = std::ldexp(1.0, -int(bits));
    for (uint32_t count = 0; count <= bins; ++count) {
        const double matched = double(count) / double(bins);
        const double j = std::max(0.0, std::min(1.0, (matched - random) / (1.0 - random)));
        double distance = j >= 1.0 ? 0.0 : j <= 0.0 ? 1.0 :
            -std::log(2.0 * j / (1.0 + j)) / static_cast<double>(k);
        if (!std::isfinite(distance) || distance >= 1.0) distance = 1.0;
        else if (distance <= 0.0) distance = 0.0;
        distances_[count] = distance;
    }
}

const uint16_t* Data::row(uint32_t id) const {
    if (id >= size() || values_.empty())
        throw std::out_of_range("BinDash decoded row unavailable");
    return values_.data() + size_t(id) * bins;
}

Data::Data(const Data& source, int node)
    : bins(source.bins), bits(source.bits), k(source.k), seed(source.seed), size_(source.size_),
      values_(source.values_.begin(), source.values_.end(), rabbit_numa::Allocator<uint16_t>(node)),
      packed_(source.packed_.begin(), source.packed_.end(), rabbit_numa::Allocator<uint64_t>(node)),
      distances_(source.distances_) {}

const uint64_t* Data::signatures(uint32_t id) const {
    return packed_.data() + size_t(id) * packedWords();
}

uint32_t Data::common(uint32_t a, uint32_t b) const {
    return static_cast<uint32_t>(Sketch::BinDash::countSameBits(
        signatures(a), signatures(b), bins / 64, bits));
}

uint32_t Data::minimumCommon(double threshold) const {
    require(std::isfinite(threshold) && threshold >= 0.0 && threshold <= 1.0,
            "BinDash clustering threshold must be finite and in [0, 1]");
    if (!bins) return 0;
    uint32_t low = 0, high = bins + 1;
    while (low < high) {
        const uint32_t middle = low + (high - low) / 2;
        if (middle <= bins && distance(middle) <= threshold) high = middle;
        else low = middle + 1;
    }
    return low;
}

Index::Index(const Index& source, int node) : keys_(source.keys_) {
    bins_.reserve(source.bins_.size());
    for (const auto& source_bin : source.bins_) {
        bins_.emplace_back(node);
        auto& target = bins_.back();
        target.values.assign(source_bin.values.begin(), source_bin.values.end());
        target.offsets.assign(source_bin.offsets.begin(), source_bin.offsets.end());
        target.ids.assign(source_bin.ids.begin(), source_bin.ids.end());
    }
}

std::shared_ptr<const NumaReplicas> NumaReplicas::create(const Data& data, const Index& index, int threads) {
    if (rabbit_numa::mode() == rabbit_numa::Mode::Off || !data.size()) return {};
    const long double readonly_bytes = index.bytes() + 4.0L * data.size() * data.bins;
    // Hardware/work-size decision only, unrelated to sequence labels or d.
    if (rabbit_numa::mode() == rabbit_numa::Mode::Auto && readonly_bytes < 64 * 1024 * 1024) return {};
    auto result = std::make_shared<NumaReplicas>();
    result->nodes = rabbit_numa::discover(threads);
    if (result->nodes.empty()) {
        return {};
    }
    // Include a conservative worst-case geometrically grown Greedy posting
    // pool plus heads. Leave >=75% of available host/cgroup memory untouched
    // by replicas; also check free/reclaimable file pages on each chosen node.
    const long double per_node = readonly_bytes + 24.0L * data.size() * data.bins + 4.0L * index.keys();
    const size_t count = result->nodes.size();
    bool fits = per_node * count <= rabbit_numa::availableMemory() / 4 &&
        count * (size_t(data.bins) * 3 + 8) < rabbit_numa::mappingLimit() / 2;
    for (const auto& node : result->nodes) fits = fits && per_node <= node.free_bytes / 2;
    if (!fits) {
        return {};
    }
    result->data.resize(count); result->index.resize(count);
    std::vector<std::exception_ptr> errors(count);
    #pragma omp parallel for num_threads(int(count)) schedule(static, 1)
    for (size_t n = 0; n < count; ++n) {
        try {
            rabbit_numa::Affinity pin(&result->nodes[n]);
            // mbind applies to fresh anonymous mappings before any first
            // touch, even when OMP affinity prevents moving a copy worker.
            result->data[n].reset(new Data(data, result->nodes[n].id));
            result->index[n].reset(new Index(index, result->nodes[n].id));
        } catch (...) { errors[n] = std::current_exception(); }
    }
    for (auto error : errors) if (error) {
        try { std::rethrow_exception(error); }
        catch (const std::exception& e) {
            std::cerr << "-----BinDash NUMA: shared fallback (" << e.what() << ")\n";
        }
        return {};
    }
    return result;
}

Posting Index::lookup(uint32_t bin, uint16_t value) const {
    const auto& source = bins_.at(bin);
    const auto found = std::lower_bound(source.values.begin(), source.values.end(), value);
    if (found == source.values.end() || *found != value) return {};
    const size_t position = found - source.values.begin();
    return {source.ids.data() + source.offsets[position],
            source.offsets[position + 1] - source.offsets[position]};
}

Index::BinView Index::binView(uint32_t bin) const {
    const auto& source = bins_.at(bin);
    return {source.values.data(), source.offsets.data(), source.ids.data(),
            source.values.size()};
}

size_t Index::bytes() const {
    size_t bytes = bins_.capacity() * sizeof(Bin);
    for (const auto& bin : bins_) bytes += bin.values.capacity() * sizeof(uint16_t) +
        bin.offsets.capacity() * sizeof(size_t) + bin.ids.capacity() * sizeof(uint32_t);
    return bytes;
}

struct Builder::Impl {
    struct Shard {
        std::mutex mutex;
        // Columns share a row-ID vector: do not repeat the 32-bit genome ID
        // in every (bin,value) entry. Only final 16-bit values are retained.
        std::vector<std::vector<uint16_t>> bins;
        std::vector<uint32_t> original_ids;
        std::vector<uint64_t> packed;
        std::vector<uint16_t> values;
        int k = 0;
        uint64_t seed = 42;
        explicit Shard(uint32_t count) : bins(count), values(count) {}
    };
    uint32_t bins;
    std::vector<std::unique_ptr<Shard>> shards;
    std::atomic<bool> finished{false};

    Impl(uint32_t count, int threads) : bins(count) {
        shards.reserve(size_t(threads));
        for (int i = 0; i < threads; ++i) shards.emplace_back(new Shard(count));
    }
};

Builder::Builder(uint32_t bins, int threads) {
    require(threads > 0, "BinDash streaming index requires positive threads");
    require(bins > 0 && bins % 64 == 0 && bins < UINT32_MAX,
            "Invalid BinDash streaming index bin count");
    impl_.reset(new Impl(bins, threads));
}

Builder::~Builder() = default;

Sketch::BinDash& Builder::scratch(int k, uint64_t seed) {
    require(!impl_->finished.load(std::memory_order_acquire), "BinDash builder is already finished");
    thread_local std::unique_ptr<Sketch::BinDash> scratch;
    if (!scratch || scratch->getNumBins() != impl_->bins ||
        scratch->getKmerSize() != k || scratch->getSeed() != seed)
        scratch.reset(new Sketch::BinDash(impl_->bins / 64, k, 16, seed));
    else scratch->reset(); // also discards a short/filtered previous genome
    return *scratch;
}

void Builder::finishSketch(Sketch::BinDash& sketch, uint32_t original_id) {
    require(!impl_->finished.load(std::memory_order_acquire),
            "BinDash streaming index is already finished");
    require(sketch.getNumBins() == impl_->bins && sketch.getBbits() == 16,
            "Incompatible sketch in BinDash streaming index");
    // OpenMP construction workers naturally own independent shards. The lock
    // also supports callers using other thread pools (or concurrent teams)
    // whose worker IDs collide; there is never a global all-postings lock.
    const size_t worker = omp_in_parallel() ? size_t(omp_get_thread_num()) :
        std::hash<std::thread::id>{}(std::this_thread::get_id());
    auto& shard = *impl_->shards[worker % impl_->shards.size()];
    std::lock_guard<std::mutex> guard(shard.mutex);
    if (!shard.k) { shard.k = sketch.getKmerSize(); shard.seed = sketch.getSeed(); }
    require(shard.k == sketch.getKmerSize() && shard.seed == sketch.getSeed(),
            "Incompatible BinDash construction parameters");
    const size_t stride = size_t(impl_->bins / 64) * 16;
    const size_t offset = shard.packed.size();
    require(offset <= shard.packed.max_size() - stride, "BinDash packed shard is too large");
    shard.packed.resize(offset + stride);
    // Densify once, write native packed words and final 16-bit values in
    // the same pass. There is no pack -> getBinValue round trip.
    sketch.finishInto(shard.values.data(), shard.packed.data() + offset);
    for (uint32_t bin = 0; bin < impl_->bins; ++bin)
        shard.bins[bin].push_back(shard.values[bin]);
    shard.original_ids.push_back(original_id);
}

std::unique_ptr<Prepared> Builder::finish(size_t n, int threads)
{
    require(threads > 0, "BinDash streaming index requires positive threads");
    require(!impl_->finished.exchange(true, std::memory_order_acq_rel),
            "BinDash streaming index finish called more than once");
    int k = 0;
    uint64_t seed = 42;
    for (const auto& shard : impl_->shards) if (!shard->original_ids.empty()) {
        if (!k) { k = shard->k; seed = shard->seed; }
        require(k == shard->k && seed == shard->seed, "Incompatible BinDash construction shards");
    }
    std::unique_ptr<Prepared> result(new Prepared(n, impl_->bins, k ? k : 19, seed));

    std::vector<uint8_t> emitted(n, 0);
    size_t count = 0;
    for (const auto& shard : impl_->shards) {
        for (uint32_t id : shard->original_ids) {
            require(id < n && !emitted[id], "Invalid or duplicate BinDash input ordinal");
            emitted[id] = 1;
            ++count;
        }
    }
    require(count == n, "Missing BinDash input ordinal");
    if (n == 0) {
        impl_->shards.clear();
        return result;
    }
    require(result->data.bins == impl_->bins, "Final BinDash bin count changed after indexing");
    require(n <= result->data.values_.max_size() / impl_->bins,
            "BinDash streaming decoded cache is too large");
    result->data.values_.resize(n * impl_->bins);
    result->index.bins_.resize(impl_->bins);
    const size_t stride = result->data.packedWords();
    require(n <= result->data.packed_.max_size() / stride, "BinDash flat packed array is too large");
    result->data.packed_.resize(n * stride);

    // Kernels and NUMA replicas own arrays and never retain sketch objects.
    std::vector<std::exception_ptr> packed_errors(impl_->shards.size());
    #pragma omp parallel for num_threads(threads) schedule(static)
    for (size_t s = 0; s < impl_->shards.size(); ++s) {
      try {
        auto& shard = *impl_->shards[s];
        require(shard.packed.size() == shard.original_ids.size() * stride,
                "Incomplete BinDash construction signatures");
        for (size_t i = 0; i < shard.original_ids.size(); ++i) {
            const uint32_t id = shard.original_ids[i];
            std::copy_n(shard.packed.data() + i * stride, stride,
                        result->data.packed_.data() + size_t(id) * stride);
        }
        std::vector<uint64_t>().swap(shard.packed);
      } catch (...) { packed_errors[s] = std::current_exception(); }
    }
    for (const auto& error : packed_errors) if (error) std::rethrow_exception(error);
    std::vector<std::exception_ptr> errors(impl_->bins);
    #pragma omp parallel for num_threads(threads) schedule(static)
    for (uint32_t bin = 0; bin < impl_->bins; ++bin) {
      try {
        auto& target = result->index.bins_[bin];
        std::vector<size_t> cursor(65536, 0);
        size_t seen = 0;
        for (auto& shard : impl_->shards) {
            auto& source = shard->bins[bin];
            require(source.size() == shard->original_ids.size(), "Incomplete BinDash construction column");
            for (size_t i = 0; i < source.size(); ++i) {
                const uint16_t value = source[i];
                const uint32_t id = shard->original_ids[i];
                result->data.values_[size_t(id) * impl_->bins + bin] = value;
                ++cursor[value]; ++seen;
            }
            // Reclaim construction memory a bin at a time while forming CSR.
            std::vector<uint16_t>().swap(source);
        }
        require(seen == n, "Incomplete BinDash streaming posting column");
        size_t nonempty = 0;
        for (size_t count : cursor) nonempty += count != 0;
        target.values.reserve(nonempty); target.offsets.reserve(nonempty + 1);
        size_t offset = 0;
        for (uint32_t value = 0; value < cursor.size(); ++value) {
            const size_t count = cursor[value];
            if (count) {
                target.values.push_back(uint16_t(value));
                target.offsets.push_back(offset);
                cursor[value] = offset; offset += count;
            }
        }
        target.offsets.push_back(offset); target.ids.resize(n);
        // Read the cache just materialized FROM POSTINGS, not any sketches.
        // Ascending final IDs makes every CSR posting deterministically sorted
        // without an O(N log N) comparison sort for every bin.
        for (uint32_t id = 0; id < n; ++id) {
            const uint16_t value = result->data.values_[size_t(id) * impl_->bins + bin];
            target.ids[cursor[value]++] = id;
        }
      } catch (...) { errors[bin] = std::current_exception(); }
    }
    for (const auto& error : errors) if (error) std::rethrow_exception(error);
    for (auto& bin : result->index.bins_) {
        result->index.keys_ += bin.values.size();
    }
    impl_->shards.clear();
    result->numa = NumaReplicas::create(result->data, result->index, threads);
    return result;
}

} // namespace rabbit_bindash
