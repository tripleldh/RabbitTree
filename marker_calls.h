#pragma once

// From profile hits to marker calls, and the bookkeeping of the searches that
// produce them: hit tables, acceptance and copy/overlap rules, window
// coordinates, work estimates, batching and memory admission. Nothing here
// consults a tree, a taxonomy or a reference score.
#include <algorithm>
#include <cctype>
#include <cerrno>
#include <cmath>
#include <condition_variable>
#include <cstdint>
#include <cstdlib>
#include <exception>
#include <fstream>
#include <map>
#include <mutex>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>
#include <chrono>

namespace rabbit_tree { namespace marker {

// Where a hit was found.
enum class Source : uint8_t { seed_window, sensitive_seed_window, full_search_fallback };
inline const char* source_name(Source source) {
    switch (source) {
        case Source::seed_window: return "seed_window";
        case Source::sensitive_seed_window: return "sensitive_seed_window";
        default: return "full_search_fallback";
    }
}

// A profile hit in a contig. Target coordinates are half open on the forward
// strand; profile columns are half open too. The two alignment strings, when
// the search kept them, hold one character per profile column of the hit.
struct Hit {
    uint32_t gene = 0;                 // index of the marker in library order
    std::string contig;
    long start = 0, end = 0;
    char strand = '+';
    int hmm_start = 0, hmm_end = 0;
    double coverage = 0;               // profile columns of the hit / profile width
    long target_length = 0;
    double evalue = 0, score = 0, bias = 0;
    long envelope_from = 0, envelope_to = 0;
    Source source = Source::seed_window;
    bool full = false;                 // as a call: accepted as a complete marker
    std::string aligned, confident;
};

namespace detail {
inline bool integer(const std::string& word, long& value) {
    if (word.empty()) return false;
    char* end = nullptr; errno = 0;
    value = std::strtol(word.c_str(), &end, 10);
    return !*end && errno == 0 && !std::isspace(static_cast<unsigned char>(word[0]));
}
inline bool real(const std::string& word, double& value) {
    if (word.empty()) return false;
    char* end = nullptr;
    value = std::strtod(word.c_str(), &end);
    return !*end && !std::isspace(static_cast<unsigned char>(word[0]));
}
inline long overlap(const Hit& a, const Hit& b) { return a.contig == b.contig ? std::max(0L, std::min(a.end, b.end) - std::max(a.start, b.start)) : 0; }
// The best hit first; ties by position.
inline void by_score(std::vector<const Hit*>& rows) {
    std::stable_sort(rows.begin(), rows.end(), [](const Hit* a, const Hit* b) {
        if (a->score != b->score) return a->score > b->score;
        if (a->contig != b->contig) return a->contig < b->contig;
        if (a->start != b->start) return a->start < b->start;
        return a->strand < b->strand;
    });
}
// Hits that are not the same stretch as a better one.
inline std::vector<const Hit*> loci(const std::vector<const Hit*>& sorted) {
    std::vector<const Hit*> kept;
    for (const Hit* h : sorted) {
        bool repeated = false;
        for (const Hit* o : kept)
            repeated = repeated || (h->strand == o->strand && h->contig == o->contig &&
                double(overlap(*h, *o)) >= .5 * double(std::min(h->end - h->start, o->end - o->start)));
        if (!repeated) kept.push_back(h);
    }
    return kept;
}
}  // namespace detail

// The hit table (--tblout) of an nhmmer search. `genes` maps the name of a
// profile to its index, `widths` holds the profile columns by index.
inline std::vector<Hit> read_hits(const std::string& path, const std::unordered_map<std::string, uint32_t>& genes, const std::vector<int>& widths) {
    std::ifstream input(path);
    if (!input) throw std::runtime_error("Cannot open " + path);
    std::vector<Hit> hits;
    for (std::string line; std::getline(input, line);) {
        if (line.find_first_not_of(" \t\r\n\v\f") == std::string::npos || line[0] == '#') continue;
        std::vector<std::string> f;
        std::istringstream stream(line);
        for (std::string word; f.size() < 15 && stream >> word;) f.push_back(word);
        if (f.size() < 15) throw std::runtime_error("Malformed nhmmer row");
        long v[7];
        for (int k = 0; k < 7; ++k) if (!detail::integer(f[size_t(4 + k)], v[k])) throw std::runtime_error("Malformed nhmmer row");
        const long hf = v[0], ht = v[1], af = v[2], at = v[3], ef = v[4], et = v[5], length = v[6];
        const std::string& strand = f[11];
        const long start = std::min(af, at) - 1, end = std::max(af, at);
        const auto gene = genes.find(f[2]);
        if (gene == genes.end() || !(1 <= hf && hf <= ht && ht <= widths[gene->second]) || (strand != "+" && strand != "-"))
            throw std::runtime_error("Invalid profile coordinates");
        if (!(0 <= start && start < end && end <= length) || (strand == "+") != (af <= at)) throw std::runtime_error("Invalid target coordinates");
        Hit h;
        h.gene = gene->second; h.contig = f[0]; h.start = start; h.end = end; h.strand = strand[0];
        h.hmm_start = int(hf - 1); h.hmm_end = int(ht); h.coverage = double(ht - hf + 1) / double(widths[gene->second]); h.target_length = length;
        if (!detail::real(f[12], h.evalue) || !detail::real(f[13], h.score) || !detail::real(f[14], h.bias)) throw std::runtime_error("Malformed nhmmer row");
        h.envelope_from = ef; h.envelope_to = et;
        hits.push_back(std::move(h));
    }
    return hits;
}

// Complete markers: significant hits covering most of the profile, one
// locus per marker, no two accepted markers on the same stretch of a contig.
// In the order in which their markers first qualify.
inline std::vector<Hit> select_hits(const std::vector<Hit>& hits) {
    std::vector<uint32_t> order;
    std::map<uint32_t, std::vector<const Hit*>> groups;
    for (const auto& h : hits)
        if (h.evalue <= 1e-7 && h.coverage >= .70) {
            auto& rows = groups[h.gene];
            if (rows.empty()) order.push_back(h.gene);
            rows.push_back(&h);
        }
    std::vector<const Hit*> chosen;
    for (uint32_t gene : order) {
        auto& rows = groups[gene];
        detail::by_score(rows);
        const auto loci = detail::loci(rows);
        if (loci.size() == 1) chosen.push_back(loci[0]);
    }
    std::set<uint32_t> conflicts;
    for (const Hit* a : chosen) for (const Hit* b : chosen)
        if (a->gene != b->gene && a->contig == b->contig && std::min(a->end, b->end) - std::max(a->start, b->start) > 20) { conflicts.insert(a->gene); conflicts.insert(b->gene); }
    std::vector<Hit> out;
    for (const Hit* h : chosen) if (!conflicts.count(h->gene)) out.push_back(*h);
    return out;
}

// Markers verified only in part: the acceptance rules of complete markers
// except the coverage cutoff. Several nonredundant segments are left
// unresolved; this is conservative and does not assert that every such
// segment is a copy. `skipped` receives why a marker with significant hits
// was not called.
inline std::vector<Hit> partial_hits(const std::vector<Hit>& hits, const std::vector<Hit>& accepted, std::map<uint32_t, std::string>* skipped = nullptr) {
    std::set<uint32_t> taken;
    for (const auto& h : accepted) taken.insert(h.gene);
    std::map<uint32_t, std::vector<const Hit*>> grouped;
    for (const auto& h : hits) if (!taken.count(h.gene) && h.evalue <= 1e-7) grouped[h.gene].push_back(&h);
    std::map<uint32_t, const Hit*> chosen;
    std::map<uint32_t, std::string> reasons;
    for (auto& item : grouped) {
        auto& rows = item.second;
        if (std::any_of(rows.begin(), rows.end(), [](const Hit* h) { return h->coverage >= .70; })) { reasons[item.first] = "not_a_coverage_only_rejection"; continue; }
        detail::by_score(rows);
        const auto loci = detail::loci(rows);
        if (loci.size() != 1) reasons[item.first] = "multiple_segments_unresolved";
        else if (std::any_of(accepted.begin(), accepted.end(), [&](const Hit& old) { return detail::overlap(*loci[0], old) > 20; })) reasons[item.first] = "existing_marker_overlap";
        else chosen[item.first] = loci[0];
    }
    std::set<uint32_t> conflicts;
    for (const auto& a : chosen) for (const auto& b : chosen)
        if (a.first != b.first && detail::overlap(*a.second, *b.second) > 20) { conflicts.insert(a.first); conflicts.insert(b.first); }
    std::vector<Hit> out;
    for (const auto& item : chosen) {
        if (conflicts.count(item.first)) reasons[item.first] = "partial_marker_overlap";
        else out.push_back(*item.second);
    }
    if (skipped) *skipped = std::move(reasons);
    return out;
}

// A stretch cut out of a contig and searched on its own.
struct WindowPlace { uint32_t input = 0; std::string contig; long start = 0, end = 0, length = 0, size = 0; };

// A hit within a window, in the coordinates of the contig. `boundary` tells
// whether it reaches an edge at which the window was cut.
inline Hit restore_hit(const Hit& hit, const WindowPlace& window, bool& boundary) {
    boundary = (window.start > 0 && hit.start < 32) || (window.end < window.length && window.size - hit.end < 32);
    Hit out = hit;
    out.contig = window.contig; out.start = window.start + hit.start; out.end = window.start + hit.end; out.target_length = window.length;
    out.envelope_from = hit.envelope_from + window.start; out.envelope_to = hit.envelope_to + window.start;
    return out;
}

// Largest DP matrix of one nhmmer process: profile width x the longest
// stretch it aligns, which HMMER bounds by a few profile lengths.
inline int64_t search_cells(int64_t width, int64_t longest) { return width * std::min(4 * width, longest); }
// Upper estimate of one nhmmer process; measured peaks stay below it
// (rpoB, 3728 columns: 0.38 GiB against 0.47).
inline int64_t search_memory(int64_t width, int64_t longest) { return (int64_t(64) << 20) + 8 * search_cells(width, longest); }
// Upper estimate of one hmmalign process (rpoB: 0.34 GiB against 0.4).
inline int64_t align_memory(int64_t width, int64_t longest) { return (int64_t(64) << 20) + 24 * width * longest; }
// Estimated nhmmer work, in profile columns x scanned bases. Every base
// passes the ungapped filter. A real locus is then aligned in full, which
// costs about as much as filtering 75 profile lengths; an assembly is
// expected to hold one locus of a marker, shared by `share` candidate regions.
inline double search_work(int64_t width, int64_t bases, int64_t share = 1) { return double(width * bases) + double(75 * width * width) / double(share); }
// Estimated work of searching a whole assembly for one marker. `enrichment`
// is how many times more seeds the assembly shares with the marker's
// references than unrelated uniform DNA would: sequence of similar
// composition passes the ungapped filter far more often, and the search
// slows down with it.
inline double genome_work(int64_t width, int64_t bases, double enrichment) { return double(width * bases) * (1 + std::pow(enrichment, 3.0) / 50); }

// Consecutive batches [first, end) of items 0..count-1 of about `budget`
// work each. Every process touches its DP matrices once, whatever it then
// computes; a batch therefore carries at least `floor` work, so that this
// fixed cost (page faults, and resident memory across concurrent processes)
// stays a small part of it. A short remainder joins the batch before it.
template<class Cost>
std::vector<std::pair<size_t, size_t>> split_work(size_t count, Cost cost, double budget, double floor) {
    const double target = std::max(budget, floor);
    std::vector<std::pair<size_t, size_t>> batches;
    size_t first = 0; double work = 0;
    for (size_t item = 0; item < count; ++item) {
        work += cost(item);
        if (work >= target) { batches.emplace_back(first, item + 1); first = item + 1; work = 0; }
    }
    if (first < count) {
        if (!batches.empty() && 2 * work < target) batches.back().second = count;
        else batches.emplace_back(first, count);
    }
    return batches;
}

// Admission control for estimated DP working sets, independent of evidence.
class MemoryBudget {
    int64_t capacity_, free_;
    std::mutex mutex_;
    std::condition_variable changed_;
public:
    explicit MemoryBudget(double gib) {
        if (!std::isfinite(gib) || gib <= 0) throw std::invalid_argument("Positive finite DP memory budget required");
        capacity_ = free_ = int64_t(gib * 1073741824.0);
    }
    int64_t capacity() const { return capacity_; }
    // work(job, seconds until its start) for every job 0..estimates.size()-1,
    // on at most `threads` threads.
    //
    // Jobs start in the given order, except that a job whose estimate does
    // not fit in the free memory is passed over until it does: a worker
    // waits only when no remaining job fits. Small jobs are deliberately
    // held to the same budget: profile DP is bound by memory bandwidth, and
    // letting them run beside the large working sets raised both the CPU
    // time (+34%) and the wall time (+9%) of the 2882-genome first pass.
    // The first failure is rethrown once the running jobs have ended.
    template<class Work>
    void run(const std::vector<int64_t>& estimates, Work work, int threads) {
        const size_t n = estimates.size();
        std::vector<int64_t> amounts(n);
        for (size_t j = 0; j < n; ++j) amounts[j] = std::min(capacity_, std::max<int64_t>(1, estimates[j]));
        std::vector<size_t> waiting(n);
        for (size_t j = 0; j < n; ++j) waiting[j] = j;
        std::exception_ptr failure;
        const auto begin = std::chrono::steady_clock::now();
        auto worker = [&] {
            for (;;) {
                size_t j;
                {
                    std::unique_lock<std::mutex> lock(mutex_);
                    for (;;) {
                        if (failure || waiting.empty()) return;
                        auto at = std::find_if(waiting.begin(), waiting.end(), [&](size_t k) { return amounts[k] <= free_; });
                        if (at != waiting.end()) { j = *at; waiting.erase(at); break; }
                        changed_.wait(lock);
                    }
                    free_ -= amounts[j];
                }
                std::exception_ptr error;
                try { work(j, std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count()); }
                catch (...) { error = std::current_exception(); }
                {
                    std::lock_guard<std::mutex> lock(mutex_);
                    if (error && !failure) failure = error;
                    free_ += amounts[j];
                }
                changed_.notify_all();
            }
        };
        std::vector<std::thread> workers;
        const size_t count = std::min<size_t>(size_t(std::max(threads, 1)), n);
        for (size_t t = 0; t < count; ++t) workers.emplace_back(worker);
        for (auto& w : workers) w.join();
        if (failure) std::rethrow_exception(failure);
    }
};

// The alignment hmmalign wrote: sequences and posterior codes by name, and
// the line that marks the profile columns.
struct Stockholm { std::map<std::string, std::string> sequences, posterior; std::string rf; };
inline Stockholm read_stockholm(const std::string& path) {
    std::ifstream input(path);
    if (!input) throw std::runtime_error("Cannot open " + path);
    Stockholm out;
    bool complete = false;
    for (std::string line; std::getline(input, line);) {
        std::vector<std::string> f;
        std::istringstream stream(line);
        for (std::string word; stream >> word;) f.push_back(word);
        if (f.empty()) continue;
        if (f[0] == "//") { complete = true; break; }
        if (f.size() >= 2 && f[0] == "#=GC" && f[1] == "RF") {
            if (f.size() < 3) throw std::runtime_error("Malformed Stockholm annotation row");
            out.rf += f[2];
        } else if (f[0] == "#=GR") {
            if (f.size() < 3) throw std::runtime_error("Malformed Stockholm annotation row");
            if (f[2] == "PP") { if (f.size() < 4) throw std::runtime_error("Malformed Stockholm annotation row"); out.posterior[f[1]] += f[3]; }
        } else if (f[0][0] != '#') {
            if (f.size() != 2) throw std::runtime_error("Malformed Stockholm sequence row");
            out.sequences[f[0]] += f[1];
        }
    }
    bool same = complete && !out.rf.empty() && out.sequences.size() == out.posterior.size();
    for (const auto& item : out.sequences) same = same && out.posterior.count(item.first);
    if (!same) throw std::runtime_error("Missing sequence-level alignment evidence");
    for (const auto& item : out.sequences) if (item.second.size() != out.rf.size()) throw std::runtime_error("Inconsistent Stockholm coordinate lengths");
    for (const auto& item : out.posterior) if (item.second.size() != out.rf.size()) throw std::runtime_error("Inconsistent Stockholm coordinate lengths");
    return out;
}

}}  // namespace rabbit_tree::marker
