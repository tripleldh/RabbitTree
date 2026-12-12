#include "marker_stage.h"
#include "allocator.h"

#include "json.h"
#include "marker_calls.h"
#include "marker_phase.h"
#include "marker_seed.h"
#include "process.h"

#include <cctype>
#include <filesystem>
#include <tuple>

namespace fs = std::filesystem;

namespace rabbit_tree {

using namespace marker;

namespace {

double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

int read_bases(const std::string& pattern) { return int(std::count(pattern.begin(), pattern.end(), '1')); }

// One profile search batch.
struct Job { std::string tag; uint32_t gene; std::string source; int64_t estimate; };

}  // namespace

struct MarkerStage::State {
    std::vector<std::string> labels, paths;
    MarkerSettings o;
    std::string out;
    // The library.
    std::vector<std::string> genes;
    std::vector<int> widths;
    std::unordered_map<std::string, uint32_t> gene_index;
    std::vector<uint32_t> by_name;                 // markers in the order of their names
    // Evidence.
    std::vector<std::vector<Hit>> found, calls;
    std::vector<std::pair<std::string, WindowPlace>> windows;
    std::unordered_map<std::string, uint32_t> window_index;
    std::vector<std::vector<uint32_t>> aliases;    // of a searched window: itself and the windows with the same DNA
    // Result.
    std::vector<std::string> rows;
    std::vector<uint8_t> mask;
    std::vector<std::pair<std::string, double>> times;
    void stage(const std::string& name, double begin) {
        times.emplace_back(name, now() - begin);
    }
    // Markers of every input without a significant hit so far, by name.
    std::vector<std::vector<uint32_t>> missing() const {
        std::vector<std::vector<uint32_t>> needed(found.size());
        std::vector<char> seen(genes.size());
        for (size_t i = 0; i < found.size(); ++i) {
            std::fill(seen.begin(), seen.end(), 0);
            for (const auto& h : found[i]) if (h.evalue <= 1e-7) seen[h.gene] = 1;
            for (uint32_t g : by_name) if (!seen[g]) needed[i].push_back(g);
        }
        return needed;
    }
    std::vector<std::string> names(const std::vector<uint32_t>& ids, size_t from, size_t to) const {
        std::vector<std::string> out;
        for (size_t k = from; k < to; ++k) out.push_back(genes[ids[k]]);
        return out;
    }
};

MarkerStage::MarkerStage(std::vector<std::string> labels, std::vector<std::string> paths, const MarkerSettings& settings,
                         const std::string& output) : state_(new State) {
    State& s = *state_;
    const auto& o = settings;
    if (labels.size() != paths.size() || labels.size() < 3 || std::set<std::string>(labels.begin(), labels.end()).size() != labels.size())
        throw std::invalid_argument("At least three uniquely labelled inputs required");
    if (o.threads < 1 || o.library.empty() || o.seed.empty()) throw std::invalid_argument("Invalid marker settings");
    s.labels = std::move(labels); s.paths = std::move(paths); s.o = settings; s.out = output;
}

MarkerStage::~MarkerStage() = default;
const std::vector<std::string>& MarkerStage::labels() const { return state_->labels; }
const std::vector<std::string>& MarkerStage::rows() const { return state_->rows; }
const std::vector<uint8_t>& MarkerStage::codon_mask() const { return state_->mask; }

void MarkerStage::run(const std::function<void()>& primary_search_done) {
    State& s = *state_;
    const auto& o = s.o;
    const auto& labels = s.labels;
    const auto& paths = s.paths;
    const std::string& out = s.out;
    const int threads = o.threads;
    const double started = now();
    if (!fs::create_directories(out)) throw std::runtime_error("Output directory already exists");
    for (const char* name : {"windows", "search", "fallback"}) fs::create_directory(fs::path(out) / name);
    {
        const json::Value profiles = json::parse(json::read_file(o.library + "/profiles.json"));
        for (const auto& profile : profiles.at("profiles").items()) {
            s.gene_index[profile.at("gene").text()] = uint32_t(s.genes.size());
            s.genes.push_back(profile.at("gene").text());
            s.widths.push_back(int(profile.at("columns").integer()));
        }
        if (s.genes.empty() || s.gene_index.size() != s.genes.size()) throw std::runtime_error("Marker library without distinct profiles");
        s.by_name.resize(s.genes.size());
        for (uint32_t g = 0; g < s.genes.size(); ++g) s.by_name[g] = g;
        std::sort(s.by_name.begin(), s.by_name.end(), [&](uint32_t a, uint32_t b) { return s.genes[a] < s.genes[b]; });
    }
    const auto& genes = s.genes;
    const auto& widths = s.widths;
    const size_t inputs = paths.size();
    MemoryBudget memory(o.dp_memory_gib);
    const std::vector<std::pair<std::string, std::string>> process_environment{{"OMP_NUM_THREADS", "1"}, {"OPENBLAS_NUM_THREADS", "1"}, {"LC_ALL", "C"}};
    auto profile_path = [&](uint32_t gene) { return o.library + "/profiles/" + genes[gene] + ".hmm"; };

    double begin = now();
    std::vector<std::pair<std::string, std::string>> refs;
    std::unordered_map<std::string, int> profile_context;
    for (const auto& gene : genes) {
        std::vector<std::string> ids, sequences;
        read_fasta(o.library + "/reference_dna/" + gene + ".fna", ids, sequences);
        for (auto& sequence : sequences) refs.emplace_back(gene, std::move(sequence));
        std::ifstream model(o.library + "/profiles/" + gene + ".hmm");
        int longest = -1;
        for (std::string line; std::getline(model, line);)
            if (line.compare(0, 4, "MAXL") == 0) { const auto f = words(line); if (f.size() >= 2) longest = std::stoi(f[1]); break; }
        if (longest < 0) throw std::runtime_error("Profile of " + gene + " states no MAXL");
        profile_context[gene] = longest;
    }
    Index index(refs, read_bases(o.seed), 64, 3, 128, o.seed);
    index.set_chance(o.seed_chance);
    // Each DNA profile's MAXL of real context is kept on both sides of a seed window.
    index.set_padding(profile_context);
    if (index.genes() != genes) throw std::runtime_error("Every marker of the library needs reference DNA");
    const IndexStats index_stats = index.stats();
    s.stage("index", begin);

    begin = now();
    auto& found = s.found;
    found.assign(inputs, {});
    uint64_t scanned_bases = 0;
    size_t unique_windows = 0, fallback_assemblies = 0, fallback_jobs = 0, fallback_pairs = 0;
    {
        Scan scan = index.collect(paths, threads);
        // Bases and, per marker, shared seeds of every assembly.
        std::vector<uint64_t> bases(inputs);
        std::vector<std::vector<uint64_t>> shared(inputs);
        for (size_t i = 0; i < inputs; ++i) {
            const auto& r = scan.results()[i];
            bases[i] = r.bases; shared[i].assign(r.gene_anchors.begin(), r.gene_anchors.end());
            scanned_bases += r.bases;
        }
        s.stage("scan", begin);
        begin = now();
        std::unordered_map<std::string, double> job_cost;
        // Search batches of one scan. The window DNA stays with the scan,
        // which also writes the batch files; it is released afterwards.
        auto window_jobs = [&](Scan& windows_of, const std::string& prefix) {
            // Reuse only identical DNA under the SAME profile. Preserve
            // every occurrence, coordinate and alternative-copy check.
            const auto first = windows_of.first_identical(threads);
            std::vector<uint32_t> named(first.size());        // window of this scan -> window of the run
            std::vector<uint64_t> id_of;                      // the reverse, for the windows of this scan
            std::vector<double> cost(first.size());
            const size_t base_index = s.windows.size();
            std::vector<std::vector<uint32_t>> per_gene(genes.size());
            std::vector<uint32_t> gene_order;
            std::vector<int64_t> candidates(genes.size());
            uint64_t uid = 0;
            for (size_t i = 0; i < windows_of.results().size(); ++i) {
                const auto& r = windows_of.results()[i];
                std::fill(candidates.begin(), candidates.end(), 0);
                for (const auto& w : r.windows) ++candidates[w.gene];
                for (size_t j = 0; j < r.windows.size(); ++j, ++uid) {
                    const auto& w = r.windows[j];
                    const uint32_t at = uint32_t(s.windows.size());
                    WindowPlace place;
                    place.input = uint32_t(i); place.contig.assign(w.contig.data(), w.contig.size());
                    place.start = long(w.start); place.end = long(w.end); place.length = long(w.length); place.size = long(w.sequence.size());
                    s.windows.emplace_back(prefix + "W" + std::to_string(i) + "_" + std::to_string(j), std::move(place));
                    s.window_index[s.windows.back().first] = at;
                    s.aliases.emplace_back();
                    named[uid] = at; id_of.push_back(uid);
                    cost[uid] = search_work(widths[w.gene], int64_t(w.sequence.size()), candidates[w.gene]);
                    if (first[uid] == uid) {
                        s.aliases[at].push_back(at);
                        if (per_gene[w.gene].empty()) gene_order.push_back(w.gene);
                        per_gene[w.gene].push_back(at); ++unique_windows;
                    } else s.aliases[named[first[uid]]].push_back(at);
                }
            }
            auto cost_of = [&](uint32_t window) { return cost[id_of[window - base_index]]; };
            auto size_of = [&](uint32_t window) { return int64_t(s.windows[window].second.size); };
            // Size batches by estimated profile work. Multiple batches per
            // thread let workers pick up the tail of a long profile search.
            double total = 0, largest_work = 0, launch_floor = 0;
            int64_t largest_workspace = 0;
            std::vector<int64_t> longest(genes.size());
            for (uint32_t gene : gene_order) {
                double work = 0;
                for (uint32_t window : per_gene[gene]) {
                    const double cost = cost_of(window);
                    total += cost;
                    work += cost;
                    longest[gene] = std::max(longest[gene], size_of(window));
                }
                largest_workspace = std::max(largest_workspace, search_memory(widths[gene], longest[gene]));
                if (work > largest_work) {
                    largest_work = work;
                    launch_floor = double(80 * search_cells(widths[gene], longest[gene]));
                }
            }
            const double fine_work = total / (4.0 * threads);
            const double per_lane = double(memory.capacity()) / threads;
            const bool memory_limited = fine_work >= launch_floor && largest_workspace > per_lane;
            std::vector<Job> jobs;
            std::vector<Scan::Batch> files;
            for (uint32_t gene : gene_order) {
                auto& members = per_gene[gene];
                // Each process retains workspace for its longest window. Pack
                // similar DP footprints together so shorter windows share a
                // smaller high-water mark. Keep input order for equal footprints.
                std::stable_sort(members.begin(), members.end(), [&](uint32_t a, uint32_t b) {
                    return search_cells(widths[gene], size_of(a)) > search_cells(widths[gene], size_of(b));
                });
                const auto length = longest[gene];
                const double floor = double(80 * search_cells(widths[gene], length));
                // Subdivide only when the busiest profile can amortize its
                // DP workspace at that granularity. Otherwise keep two batches
                // per memory-admissible lane, avoiding short-lived processes.
                const auto workspace = search_memory(widths[gene], length);
                const auto lanes = std::clamp<int64_t>(memory.capacity() / workspace, 1, threads);
                const double budget = fine_work >= launch_floor ? fine_work : total / (2.0 * lanes);
                // Smaller jobs can fill gaps between large reservations. Scale
                // their batches down, but keep their priority in the queue.
                const double fraction = memory_limited ? std::min(1.0, workspace / per_lane) : 1.0;
                const auto batches = split_work(members.size(), [&](size_t k) { return cost_of(members[k]); }, budget * fraction, floor);
                for (size_t batch = 0; batch < batches.size(); ++batch) {
                    const std::string tag = prefix + genes[gene] + "_" + std::to_string(batch);
                    Scan::Batch file;
                    file.path = out + "/windows/" + tag + ".fna";
                    int64_t largest = 0; double work = 0;
                    for (size_t k = batches[batch].first; k < batches[batch].second; ++k) {
                        file.windows.push_back(id_of[members[k] - base_index]); file.names.push_back(s.windows[members[k]].first);
                        largest = std::max(largest, size_of(members[k])); work += cost_of(members[k]);
                    }
                    jobs.push_back({tag, gene, file.path, search_memory(widths[gene], largest)});
                    job_cost[tag] = work / fraction;
                    files.push_back(std::move(file));
                }
            }
            windows_of.write(files, threads);
            windows_of.release();
            settle_freed_memory(); // hand the seed-window buffers back before the DP workers start
            std::stable_sort(jobs.begin(), jobs.end(), [&](const Job& a, const Job& b) { return job_cost[a.tag] > job_cost[b.tag]; });
            return jobs;
        };
        auto search_job = [&](const Job& job) {
            const std::string target = out + "/search/" + job.tag + ".tbl", report = out + "/search/" + job.tag + ".out";
            Command command;
            // Use the same executable in an isolated worker: DP memory is
            // returned to the system before the next batch takes its slot.
            command.executable = "/proc/self/exe";
            command.arguments = {"rabbittree", "--nhmmer-batch", profile_path(job.gene),
                                 job.source, target, report};
            command.output = out + "/search/" + job.tag + ".log"; command.exclusive = true;
            command.environment = process_environment; command.timeout = 600;
            run_command(command);
            auto hits = read_hits(target, s.gene_index, widths);
            const auto alignments = search_alignments(report, genes[job.gene]);
            std::map<std::tuple<std::string, long, long, char>, const SearchAlignment*> rows;
            for (const auto& a : alignments) rows[std::make_tuple(a.target, std::min(a.from, a.to) - 1, std::max(a.from, a.to), a.from <= a.to ? '+' : '-')] = &a;
            for (auto& h : hits) {
                const auto row = rows.find(std::make_tuple(h.contig, h.start, h.end, h.strand));
                if (row == rows.end() || row->second->hmm_from - 1 != h.hmm_start || row->second->hmm_to != h.hmm_end)
                    throw std::runtime_error("Search report and hit table disagree: " + job.tag);
                h.confident = row->second->confident;
            }
            fs::remove(report);
            fs::remove(target);
            fs::remove(command.output);
            return hits;
        };
        auto search = [&](const std::vector<Job>& jobs) {
            std::vector<std::vector<Hit>> results(jobs.size());
            std::vector<int64_t> estimates;
            for (const auto& job : jobs) estimates.push_back(job.estimate);
            memory.run(estimates, [&](size_t j) { results[j] = search_job(jobs[j]); }, threads);
            return results;
        };
        std::vector<std::set<uint32_t>> boundary(inputs);
        auto restore = [&](std::vector<std::vector<Hit>>& results) {
            for (auto& hits : results)
                for (auto& h : hits) {
                    const auto window = s.window_index.find(h.contig);
                    if (window == s.window_index.end()) throw std::runtime_error("Hit in an unknown window: " + h.contig);
                    for (uint32_t alias : s.aliases[window->second]) {
                        bool edge = false;
                        Hit restored = restore_hit(h, s.windows[alias].second, edge);
                        const uint32_t input = s.windows[alias].second.input;
                        if (edge) boundary[input].insert(h.gene);
                        found[input].push_back(std::move(restored));
                    }
                }
        };
        {
            const auto jobs = window_jobs(scan, "first_");
            auto results = search(jobs);
            restore(results);
        }
        s.stage("window_profile_search", begin);
        if (primary_search_done) primary_search_done();
        // Recover short/divergent loci using a more sensitive positional index,
        // ONLY for marker/sample combinations with no significant first-pass hit.
        if (!o.sensitive_seed.empty()) {
            begin = now();
            const auto needed = s.missing();
            std::vector<std::vector<std::string>> wanted(inputs);
            for (size_t i = 0; i < inputs; ++i) wanted[i] = s.names(needed[i], 0, needed[i].size());
            Index sensitive(refs, read_bases(o.sensitive_seed), 64, 3, 128, o.sensitive_seed);
            sensitive.set_chance(o.sensitive_seed_chance);
            sensitive.set_padding(profile_context);
            Scan extra = sensitive.collect(paths, threads, wanted);
            const auto jobs = window_jobs(extra, "sensitive_");
            auto results = search(jobs);
            restore(results);
            s.stage("sensitive_window_search", begin);
        }
        begin = now();
        // A cropped target can change HMMER's domain decomposition: a marker
        // whose hit touches a window boundary is searched again in its
        // original contigs, like a marker without a significant hit.
        std::vector<std::pair<size_t, std::vector<char>>> fallback_needed;
        for (size_t i = 0; i < inputs; ++i) {
            std::vector<char> needed(genes.size(), 1);
            for (const auto& h : found[i]) if (h.evalue <= 1e-7) needed[h.gene] = 0;
            for (uint32_t gene : boundary[i]) needed[gene] = 1;
            if (std::find(needed.begin(), needed.end(), 1) != needed.end()) fallback_needed.emplace_back(i, std::move(needed));
        }
        // Every (assembly, marker) pair is an independent search of WHOLE original
        // contigs with identical settings, run as its own process and the slowest
        // expected first. Contigs are searched independently of one another, so a
        // pair expected to outlast the others is searched as several files of
        // whole contigs at once.
        const double chance_rate = 2.0 / double(uint64_t(1) << (2 * read_bases(o.seed)));  // a seed matches unrelated uniform DNA on either strand
        struct Pair { size_t input; uint32_t gene; double work; };
        std::vector<Pair> pairs;
        double total = 0;
        for (const auto& item : fallback_needed)
            for (uint32_t gene = 0; gene < genes.size(); ++gene) if (item.second[gene]) {
                const size_t i = item.first;
                const double enrichment = double(shared[i][gene]) / (chance_rate * double(bases[i]) * double(index_stats.reference_bases[gene]));
                pairs.push_back({i, gene, genome_work(widths[gene], int64_t(bases[i]), enrichment)});
                total += pairs.back().work;
            }
        const double fallback_budget = std::max(1.0, total / double(4 * threads));
        std::map<size_t, int> pieces;
        for (const auto& pair : pairs) {
            const double wanted = std::min(double(threads), std::ceil(pair.work / fallback_budget));
            if (wanted > 1) { auto& count = pieces.emplace(pair.input, 1).first->second; count = std::max(count, int(wanted)); }
        }
        std::vector<std::pair<std::string, std::vector<std::string>>> split;
        for (const auto& piece : pieces) {
            std::vector<std::string> files;
            for (int part = 0; part < piece.second; ++part) files.push_back(out + "/fallback/" + std::to_string(piece.first) + "_" + std::to_string(part) + ".fna");
            split.emplace_back(paths[piece.first], std::move(files));
        }
        // Easel opens *.gz through a shell. For whole-assembly recovery use
        // our zlib reader once per compressed input and share its plain FASTA
        // across all missing markers. Preserve the original contig order.
        std::map<size_t, std::string> unpacked;
        for (const auto& item : fallback_needed) {
            const size_t i = item.first;
            auto ext = fs::path(paths[i]).extension().string();
            for (char& c : ext) c = char(std::tolower(static_cast<unsigned char>(c)));
            if (ext != ".gz") continue;
            auto& file = unpacked[i];
            file = out + "/fallback/" + std::to_string(i) + ".fna";
            split.push_back({paths[i], {file}});
        }
        const auto written = split_contigs(split, threads);
        std::map<size_t, std::vector<std::pair<std::string, uint64_t>>> parts;
        {
            size_t k = 0;
            for (const auto& piece : pieces) {
                auto& kept = parts[piece.first];
                for (size_t part = 0; part < written[k].size(); ++part) if (written[k][part]) kept.emplace_back(split[k].second[part], written[k][part]);
                ++k;
            }
        }
        std::vector<Job> jobs;
        std::vector<size_t> job_pair;
        std::vector<double> job_work;
        for (size_t p = 0; p < pairs.size(); ++p) {
            const auto& pair = pairs[p];
            const auto full = unpacked.find(pair.input);
            std::vector<std::pair<std::string, uint64_t>> targets{
                {full == unpacked.end() ? paths[pair.input] : full->second, bases[pair.input]}};
            const auto split_input = parts.find(pair.input);
            if (pair.work > fallback_budget && split_input != parts.end() && split_input->second.size() > 1) targets = split_input->second;
            for (size_t part = 0; part < targets.size(); ++part) {
                jobs.push_back({"fallback_" + std::to_string(pair.input) + "_" + std::to_string(part) + "_" + genes[pair.gene], pair.gene, targets[part].first,
                                search_memory(widths[pair.gene], int64_t(targets[part].second))});
                job_pair.push_back(p);
                job_work.push_back(pair.work * double(targets[part].second) / double(bases[pair.input]));
            }
        }
        std::vector<size_t> order(jobs.size());
        for (size_t k = 0; k < order.size(); ++k) order[k] = k;
        std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return job_work[a] > job_work[b]; });
        std::vector<Job> ordered;
        for (size_t k : order) ordered.push_back(jobs[k]);
        auto results = search(ordered);
        // The hits of a pair, its jobs in the order they were listed.
        std::vector<std::vector<size_t>> of_pair(pairs.size());
        {
            std::vector<size_t> position(jobs.size());
            for (size_t at = 0; at < order.size(); ++at) position[order[at]] = at;
            for (size_t k = 0; k < jobs.size(); ++k) of_pair[job_pair[k]].push_back(position[k]);
        }
        size_t p = 0;
        for (const auto& item : fallback_needed) {
            auto& hits = found[item.first];
            hits.erase(std::remove_if(hits.begin(), hits.end(), [&](const Hit& h) { return item.second[h.gene] != 0; }), hits.end());
            for (; p < pairs.size() && pairs[p].input == item.first; ++p)
                for (size_t at : of_pair[p])
                    for (auto& h : results[at]) hits.push_back(std::move(h));
        }
        fallback_assemblies = fallback_needed.size(); fallback_jobs = jobs.size(); fallback_pairs = pairs.size();
        s.stage("fallback_search", begin);
    }

    // Only clean the batch directories created under this run's new output.
    // A whole-assembly fallback may have read the original FASTA directly.
    for (const char* name : {"windows", "search", "fallback"}) fs::remove_all(fs::path(out) / name);

    // Marker calls.
    begin = now();
    auto& calls = s.calls;
    calls.assign(inputs, {});
    #pragma omp parallel for schedule(dynamic, 16) num_threads(threads)
    for (size_t i = 0; i < inputs; ++i) {
        auto accepted = select_hits(found[i]);
        auto partial = partial_hits(found[i], accepted);
        for (auto& h : accepted) { h.full = true; calls[i].push_back(std::move(h)); }
        for (auto& h : partial) { h.full = false; calls[i].push_back(std::move(h)); }
        std::sort(calls[i].begin(), calls[i].end(), [](const Hit& a, const Hit& b) { return a.gene < b.gene; });
    }
    size_t full_calls = 0, partial_calls = 0;
    for (const auto& selected : calls) for (const auto& h : selected) (h.full ? full_calls : partial_calls) += 1;
    // Of every input, the profile columns of each called marker.
    std::vector<std::vector<std::string>> columns(inputs, std::vector<std::string>(genes.size()));
    // Every call is a hit the search has already aligned to its profile:
    // those columns are the alignment. Nothing is extracted or realigned.
    // Complete and partial markers alike keep the bases A, C, G, T that
    // the search placed with posterior code 9 or *.
    for (size_t i = 0; i < inputs; ++i)
        for (const auto& h : calls[i]) {
            const size_t width = size_t(widths[h.gene]);
            if (h.confident.size() != size_t(h.hmm_end - h.hmm_start) || size_t(h.hmm_end) > width) throw std::runtime_error("Profile width mismatch");
            auto& row = columns[i][h.gene];
            row.assign(size_t(h.hmm_start), '-'); row += h.confident; row.append(width - size_t(h.hmm_end), '-');
        }
    found.clear();
    calls.clear();
    size_t profile_columns = 0;
    for (int width : widths) profile_columns += size_t(width);
    auto& rows = s.rows;
    rows.assign(inputs, std::string());
    for (size_t i = 0; i < inputs; ++i) {
        auto& row = rows[i];
        row.reserve(profile_columns);
        for (uint32_t g = 0; g < genes.size(); ++g) {
            if (columns[i][g].empty()) row.append(size_t(widths[g]), '-');
            else if (columns[i][g].size() != size_t(widths[g])) throw std::runtime_error("Profile width mismatch");
            else row += columns[i][g];
        }
        if (row.find_first_of("ACGT") == std::string::npos) throw std::runtime_error("Zero-evidence sample; refuse to drop leaves: " + labels[i]);
    }
    columns.clear(); columns.shrink_to_fit();
    write_rows(out + "/markers.fna", labels, rows);
    s.stage("alignment", begin);

    // Reliable first and second codon positions.
    begin = now();
    const LibraryPhases phases = library_phases(o.library);
    if (phases.phase.size() != profile_columns) throw std::runtime_error("Phases do not cover the profile columns");
    const size_t selected_columns = codon_mask_for_rows(rows, phases.phase, s.mask);
    s.stage("codon_column_projection", begin);
    const double total = now() - started;
    json::Value metrics = json::Value::object();
    metrics.add("state", "complete"); metrics.add("seconds", total);
    json::Value timings = json::Value::object();
    for (const auto& stage : s.times) timings.add(stage.first, stage.second);
    metrics.add("timings", std::move(timings));
    metrics.add("threads", threads);
    metrics.add("dp_memory_gib", o.dp_memory_gib);
    metrics.add("search", "nhmmer-cpp");
    metrics.add("profile_columns", profile_columns);
    metrics.add("columns", selected_columns);
    metrics.add("taxa", inputs);
    uint64_t window_bases = 0;
    for (const auto& window : s.windows) window_bases += uint64_t(window.second.size);
    metrics.add("seed_windows", s.windows.size()); metrics.add("searched_unique_windows", unique_windows); metrics.add("window_bases", window_bases);
    metrics.add("scanned_bases", scanned_bases); metrics.add("fallback_assemblies", fallback_assemblies); metrics.add("fallback_jobs", fallback_jobs);
    metrics.add("fallback_marker_pairs", fallback_pairs); metrics.add("accepted_complete_markers", full_calls); metrics.add("partial_markers", partial_calls);
    json::put(out + "/metrics.json", metrics);
}

}  // namespace rabbit_tree
