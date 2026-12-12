#include "bindash_index.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <exception>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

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

const uint16_t* Data::postingRanks(uint32_t id) const {
    if (id >= size() || ranks_.empty())
        throw std::out_of_range("BinDash posting ranks unavailable");
    return ranks_.data() + size_t(id) * bins;
}

Data::Data(const Data& source, int node)
    : bins(source.bins), bits(source.bits), k(source.k), seed(source.seed), size_(source.size_),
      ranks_(source.ranks_.begin(), source.ranks_.end(), rabbit_numa::Allocator<uint16_t>(node)),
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
        count * (size_t(data.bins) * 2 + 8) < rabbit_numa::mappingLimit() / 2;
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

size_t Index::bytes() const {
    size_t bytes = bins_.capacity() * sizeof(Bin);
    for (const auto& bin : bins_)
        bytes += (bin.offsets.capacity() + bin.ids.capacity()) * sizeof(uint32_t);
    return bytes;
}

Builder::Builder(size_t n, uint32_t bins, int k, uint64_t seed)
    : result_(new Prepared(n, bins, k, seed)), emitted_(n) {
    auto& data = result_->data;
    require(n <= data.ranks_.max_size() / bins && n <= data.packed_.max_size() / data.packedWords(),
            "BinDash input is too large");
    data.ranks_.resize(n * bins);
    data.packed_.resize(n * data.packedWords());
    for (auto& flag : emitted_) flag.store(false, std::memory_order_relaxed);
}

void Builder::finishSketch(Sketch::BinDash& sketch, uint32_t id) {
    require(result_ && id < emitted_.size(), "Invalid BinDash input ordinal");
    auto& data = result_->data;
    require(sketch.getNumBins() == data.bins && sketch.getBbits() == data.bits &&
            sketch.getKmerSize() == data.k && sketch.getSeed() == data.seed,
            "Incompatible sketch in BinDash index");
    require(!emitted_[id].exchange(true, std::memory_order_relaxed), "Duplicate BinDash input ordinal");
    // Both layouts are filled by the same densification and packing pass.
    sketch.finishInto(data.ranks_.data() + size_t(id) * data.bins,
                      data.packed_.data() + size_t(id) * data.packedWords());
}

std::unique_ptr<Prepared> Builder::finish(int threads) {
    require(threads > 0 && result_, "Invalid or repeated BinDash index finish");
    for (const auto& flag : emitted_)
        require(flag.load(std::memory_order_relaxed), "Missing BinDash input ordinal");
    auto result = std::move(result_);
    auto& data = result->data;
    const uint32_t n = uint32_t(data.size()); // Data bounds the sample count by INT_MAX
    if (!n) return result;
    result->index.bins_.resize(data.bins);

    // Read and write a cache line of each sample at once. The in-place
    // conversion from bin values to posting ranks needs no second row cache.
    constexpr uint32_t tile = 32; // bins is a multiple of 64
    constexpr size_t alphabet = size_t(UINT16_MAX) + 1;
    std::vector<std::exception_ptr> errors(threads);
    #pragma omp parallel num_threads(threads)
    {
        const int tid = omp_get_thread_num();
        std::vector<std::array<uint16_t, tile>> rows;
        std::vector<uint32_t> rank, cursor;
        try {
            rows.resize(n);
            rank.resize(alphabet);
            cursor.resize(std::min<size_t>(n, alphabet));
        } catch (...) { errors[tid] = std::current_exception(); }
        #pragma omp for schedule(static)
        for (uint32_t start = 0; start < data.bins; start += tile) {
            if (errors[tid]) continue;
            try {
                for (uint32_t id = 0; id < n; ++id)
                    std::copy_n(data.ranks_.data() + size_t(id) * data.bins + start, tile, rows[id].data());
                for (uint32_t col = 0; col < tile; ++col) {
                    auto& target = result->index.bins_[start + col];
                    std::fill(rank.begin(), rank.end(), UINT32_MAX);
                    uint32_t keys = 0;
                    for (auto& row : rows) {
                        auto& key = rank[row[col]];
                        if (key == UINT32_MAX) { key = keys++; cursor[key] = 0; }
                        ++cursor[key];
                        row[col] = uint16_t(key); // at most 65,536 distinct values
                    }
                    target.offsets.resize(keys + 1);
                    uint32_t offset = 0;
                    for (uint32_t key = 0; key < keys; ++key) {
                        const auto count = cursor[key];
                        target.offsets[key] = cursor[key] = offset;
                        offset += count;
                    }
                    target.offsets[keys] = offset;
                    target.ids.resize(n);
                    // Iterating in input order keeps every posting sorted.
                    for (uint32_t id = 0; id < n; ++id)
                        target.ids[cursor[rows[id][col]]++] = id;
                }
                for (uint32_t id = 0; id < n; ++id)
                    std::copy_n(rows[id].data(), tile, data.ranks_.data() + size_t(id) * data.bins + start);
            } catch (...) { errors[tid] = std::current_exception(); }
        }
    }
    for (auto e : errors) if (e) std::rethrow_exception(e);
    for (const auto& bin : result->index.bins_) result->index.keys_ += bin.offsets.size() - 1;
    result->numa = NumaReplicas::create(data, result->index, threads);
    return result;
}

} // namespace rabbit_bindash
