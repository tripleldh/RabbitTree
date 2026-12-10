#include "marker_stage.h"

#include "json.h"
#include "marker_calls.h"
#include "marker_phase.h"
#include "marker_seed.h"
#include "process.h"
#include "sha256.h"

#include <filesystem>
#include <iomanip>
#include <iostream>
#include <tuple>

namespace fs = std::filesystem;

namespace rabbit_tree {

using namespace marker;

namespace {

double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

int read_bases(const std::string& pattern) { return int(std::count(pattern.begin(), pattern.end(), '1')); }

// A search or alignment process and where it reads from.
struct Job { std::string tag; uint32_t gene; std::string source; int64_t estimate; };
struct JobMetric { std::string tag; double start_seconds = 0, execution_seconds = 0; };

struct Tier {
    std::string stage;
    size_t tasks = 0, marker_pairs = 0, hits = 0;
    uint64_t loci = 0, band_cells = 0, anchors = 0, widened = 0, flank_searches = 0;
    double thread_seconds = 0;
};

}  // namespace

struct MarkerStage::State {
    std::vector<std::string> labels, paths;
    MarkerSettings o;
    std::string out;
    std::ostream* log = nullptr;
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
    std::vector<JobMetric> job_metrics;
    // Result.
    std::vector<std::string> rows;
    std::vector<uint8_t> mask;
    MarkerSummary summary;
    bool complete = false;
    // Time, and the CPU of the external programs, by stage.
    std::vector<std::pair<std::string, double>> times;
    std::vector<ChildUsage> usage;
    ChildUsage current;
    std::mutex usage_mutex;

    void stage(const std::string& name, double begin) {
        times.emplace_back(name, now() - begin);
        { std::lock_guard<std::mutex> lock(usage_mutex); usage.push_back(current); current = ChildUsage(); }
        *log << name << ' ' << std::fixed << std::setprecision(3) << times.back().second << " s" << std::endl;
        log->unsetf(std::ios::floatfield);
    }
    void spent(const ChildUsage& child) { std::lock_guard<std::mutex> lock(usage_mutex); current.add(child); }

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

    json::Value record(const Hit& h, bool call) const {
        json::Value v = json::Value::object();
        v.add("gene", genes[h.gene]); v.add("contig", h.contig); v.add("start", h.start); v.add("end", h.end);
        v.add("strand", std::string(1, h.strand)); v.add("hmm_start", h.hmm_start); v.add("hmm_end", h.hmm_end);
        v.add("coverage", h.coverage); v.add("target_length", h.target_length); v.add("evalue", h.evalue); v.add("score", h.score);
        v.add("bias", h.bias); v.add("envelope_from", h.envelope_from); v.add("envelope_to", h.envelope_to);
        v.add("source", source_name(h.source));
        if (call) v.add("full", h.full);
        return v;
    }
};

MarkerStage::MarkerStage(std::vector<std::string> labels, std::vector<std::string> paths, const MarkerSettings& settings,
                         const std::string& output, std::ostream& log) : state_(new State) {
    State& s = *state_;
    const auto& o = settings;
    if (labels.size() != paths.size() || labels.size() < 3 || std::set<std::string>(labels.begin(), labels.end()).size() != labels.size())
        throw std::invalid_argument("At least three uniquely labelled inputs required");
    if ((o.search != "nhmmer" && o.search != "nhmmer-cpp" && o.search != "native") || (o.alignment != "search" && o.alignment != "hmmalign"))
        throw std::invalid_argument("Unknown marker search or alignment");
    if (o.hmmer.empty() && (o.search == "nhmmer" || o.alignment == "hmmalign"))
        throw std::invalid_argument("The HMMER directory is required by the nhmmer search and by hmmalign");
    if (o.threads < 1 || o.library.empty() || o.seed.empty() || o.fallback_loci < 0) throw std::invalid_argument("Invalid marker settings");
    s.labels = std::move(labels); s.paths = std::move(paths); s.o = settings; s.out = output; s.log = &log;
}

MarkerStage::~MarkerStage() = default;
const std::vector<std::string>& MarkerStage::labels() const { return state_->labels; }
const std::vector<std::string>& MarkerStage::rows() const { return state_->rows; }
const std::vector<uint8_t>& MarkerStage::codon_mask() const { return state_->mask; }

const MarkerSummary& MarkerStage::run() {
    State& s = *state_;
    const auto& o = s.o;
    const auto& labels = s.labels;
    const auto& paths = s.paths;
    const std::string& out = s.out;
    const int threads = o.threads;
    const double started = now();
    if (!fs::create_directories(out)) throw std::runtime_error("Output directory already exists");
    for (const char* name : {"windows", "search", "fallback", "alignments"}) fs::create_directory(fs::path(out) / name);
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
    const bool reuse = o.alignment == "search";
    uint64_t scanned_bases = 0;
    size_t unique_windows = 0, fallback_assemblies = 0, fallback_jobs = 0, fallback_pairs = 0;
    std::vector<Tier> tiers;
    if (o.search == "native") {
        // Every candidate locus is aligned to the profile of its marker by
        // the scan itself, in the contig it lies in: no windows, no batches
        // and no other program. Markers without a significant hit are looked
        // for again with shorter seeds, twice; the last time only the best
        // seed chains of a marker are aligned.
        auto tier = [&](const char* name, Source source, Index& finder, const std::vector<std::vector<uint32_t>>* needed, size_t chunk) {
            const double tier_begin = now();
            std::vector<size_t> task_input;
            std::vector<std::string> task_paths;
            std::vector<std::vector<std::string>> task_genes;
            Tier t; t.stage = name;
            if (!needed) {
                for (size_t i = 0; i < inputs; ++i) { task_input.push_back(i); task_paths.push_back(paths[i]); }
                t.marker_pairs = genes.size() * inputs;
            } else {
                // An input missing many markers is scanned as several tasks.
                for (size_t i = 0; i < inputs; ++i) {
                    const auto& wanted = (*needed)[i];
                    t.marker_pairs += wanted.size();
                    const size_t step = chunk ? chunk : wanted.size();
                    for (size_t k = 0; k < wanted.size(); k += step) {
                        task_input.push_back(i); task_paths.push_back(paths[i]);
                        task_genes.push_back(s.names(wanted, k, std::min(wanted.size(), k + step)));
                    }
                }
            }
            if (!needed) finder.attach(o.library);
            else finder.share_profiles(index);
            finder.set_band(o.band_width, o.band_spread, 3, true, float(o.band_posterior));
            uint64_t bases = 0;
            if (!task_input.empty()) {
                const Found reports = finder.align(task_paths, threads, task_genes);
                for (size_t k = 0; k < task_input.size(); ++k) {
                    const auto& r = reports.results[k];
                    auto& hits = found[task_input[k]];
                    for (const auto& a : r.hits) {
                        Hit h;
                        h.gene = a.gene; h.contig.assign(a.contig.data(), a.contig.size()); h.start = long(a.start); h.end = long(a.end);
                        h.strand = a.reverse ? '-' : '+'; h.hmm_start = a.hmm_from - 1; h.hmm_end = a.hmm_to;
                        h.coverage = double(a.hmm_to - a.hmm_from + 1) / double(widths[a.gene]); h.target_length = long(a.length);
                        h.evalue = a.evalue; h.score = a.score; h.bias = a.bias;
                        h.envelope_from = long(a.envelope_from); h.envelope_to = long(a.envelope_to); h.source = source;
                        h.aligned.assign(a.aligned.data(), a.aligned.size()); h.confident.assign(a.confident.data(), a.confident.size());
                        hits.push_back(std::move(h));
                    }
                    t.hits += r.hits.size(); t.loci += r.loci; t.band_cells += r.cells; t.anchors += r.anchors; t.widened += r.widened;
                    t.flank_searches += r.searched; t.thread_seconds += r.seconds; bases += r.bases;
                }
            }
            t.tasks = task_input.size();
            tiers.push_back(t);
            s.stage(name, tier_begin);
            return bases;
        };
        scanned_bases = tier("native_profile_search", Source::seed_window, index, nullptr, 0);
        if (!o.sensitive_seed.empty()) {
            Index sensitive(refs, read_bases(o.sensitive_seed), 64, 3, 128, o.sensitive_seed);
            sensitive.set_chance(o.sensitive_seed_chance);
            const auto needed = s.missing();
            tier("native_sensitive_search", Source::sensitive_seed_window, sensitive, &needed, 0);
        }
        if (!o.fallback_seed.empty()) {
            Index last(refs, read_bases(o.fallback_seed), 64, 3, 128, o.fallback_seed);
            last.set_chance(o.fallback_seed_chance);
            last.set_budget(o.fallback_loci);
            const auto needed = s.missing();
            for (const auto& wanted : needed) { fallback_assemblies += !wanted.empty(); fallback_pairs += wanted.size(); }
            tier("native_fallback_search", Source::full_search_fallback, last, &needed, 4);
        }
    } else {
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
            // Balance estimated profile work, not the number of FASTA records:
            // two batches per thread, started largest first. Scanning one base
            // against one profile column costs about as much as first touching
            // one byte, so ten times the DP matrices is the least work per batch.
            double total = 0;
            for (uint32_t gene : gene_order) for (uint32_t window : per_gene[gene]) total += cost_of(window);
            const double budget = std::max(1.0, total / double(2 * threads));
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
                int64_t longest = 0;
                for (uint32_t window : members) longest = std::max(longest, size_of(window));
                const double floor = double(80 * search_cells(widths[gene], longest));
                // A large profile can occupy only a fraction of the available
                // workers under the DP memory budget; amortize each such launch.
                const int64_t lanes = std::max<int64_t>(1, std::min<int64_t>(threads, memory.capacity() / search_memory(widths[gene], longest)));
                const double batch_work = budget * double(threads) / double(lanes);
                const auto batches = split_work(members.size(), [&](size_t k) { return cost_of(members[k]); }, batch_work, floor);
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
                    job_cost[tag] = work;
                    files.push_back(std::move(file));
                }
            }
            windows_of.write(files, threads);
            windows_of.release();
            std::stable_sort(jobs.begin(), jobs.end(), [&](const Job& a, const Job& b) { return job_cost[a.tag] > job_cost[b.tag]; });
            return jobs;
        };
        auto search_job = [&](const Job& job, double waited, JobMetric& metric) {
            const std::string target = out + "/search/" + job.tag + ".tbl", report = out + "/search/" + job.tag + ".out";
            Command command;
            // The search aligns every hit it reports; printing those alignments costs it nothing more.
            if (o.search == "nhmmer-cpp") {
                // Use the same executable in an isolated worker: DP memory is
                // returned to the system before the next batch takes its slot.
                command.arguments = {"/proc/self/exe", "--nhmmer-batch", profile_path(job.gene),
                                     job.source, target, reuse ? report : "-"};
            } else {
                command.arguments = {o.hmmer + "/nhmmer", "--cpu", "0", "--seed", "42", "--dna", "--tformat", "fasta", "-Z", "10", "-E", "1e-7", "--incE", "1e-7"};
                if (reuse) command.arguments.insert(command.arguments.end(), {"--notextw", "-o", report});
                else command.arguments.insert(command.arguments.end(), {"--noali", "-o", "/dev/null"});
                command.arguments.insert(command.arguments.end(), {"--tblout", target, profile_path(job.gene), job.source});
            }
            command.output = out + "/search/" + job.tag + ".log"; command.exclusive = true;
            command.environment = process_environment; command.timeout = 600;
            const double launched = now();
            s.spent(run_command(command));
            metric.tag = job.tag; metric.start_seconds = waited; metric.execution_seconds = now() - launched;
            auto hits = read_hits(target, s.gene_index, widths);
            if (reuse) {
                const auto alignments = search_alignments(report, genes[job.gene]);
                std::map<std::tuple<std::string, long, long, char>, const SearchAlignment*> rows;
                for (const auto& a : alignments) rows[std::make_tuple(a.target, std::min(a.from, a.to) - 1, std::max(a.from, a.to), a.from <= a.to ? '+' : '-')] = &a;
                for (auto& h : hits) {
                    const auto row = rows.find(std::make_tuple(h.contig, h.start, h.end, h.strand));
                    if (row == rows.end() || row->second->hmm_from - 1 != h.hmm_start || row->second->hmm_to != h.hmm_end)
                        throw std::runtime_error("Search report and hit table disagree: " + job.tag);
                    h.aligned = row->second->aligned; h.confident = row->second->confident;
                }
                fs::remove(report);
            }
            return hits;
        };
        auto search = [&](const std::vector<Job>& jobs) {
            std::vector<std::vector<Hit>> results(jobs.size());
            std::vector<JobMetric> metrics(jobs.size());
            std::vector<int64_t> estimates;
            for (const auto& job : jobs) estimates.push_back(job.estimate);
            memory.run(estimates, [&](size_t j, double waited) { results[j] = search_job(jobs[j], waited, metrics[j]); }, threads);
            s.job_metrics.insert(s.job_metrics.end(), metrics.begin(), metrics.end());
            return results;
        };
        std::vector<std::set<uint32_t>> boundary(inputs);
        auto restore = [&](std::vector<std::vector<Hit>>& results, Source source) {
            for (auto& hits : results)
                for (auto& h : hits) {
                    const auto window = s.window_index.find(h.contig);
                    if (window == s.window_index.end()) throw std::runtime_error("Hit in an unknown window: " + h.contig);
                    for (uint32_t alias : s.aliases[window->second]) {
                        bool edge = false;
                        Hit restored = restore_hit(h, s.windows[alias].second, edge);
                        restored.source = source;
                        const uint32_t input = s.windows[alias].second.input;
                        if (edge) boundary[input].insert(h.gene);
                        found[input].push_back(std::move(restored));
                    }
                }
        };
        {
            const auto jobs = window_jobs(scan, "first_");
            auto results = search(jobs);
            restore(results, Source::seed_window);
        }
        s.stage("window_profile_search", begin);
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
            restore(results, Source::sensitive_seed_window);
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
            std::vector<std::pair<std::string, uint64_t>> targets{{paths[pair.input], bases[pair.input]}};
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
                    for (auto& h : results[at]) { h.source = Source::full_search_fallback; hits.push_back(std::move(h)); }
        }
        fallback_assemblies = fallback_needed.size(); fallback_jobs = jobs.size(); fallback_pairs = pairs.size();
        s.stage("fallback_search", begin);
    }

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
    json::Value alignment_detail = json::Value::object();
    if (reuse) {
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
        alignment_detail.add("source", "search");
    } else {
        std::vector<std::vector<Region>> requested(inputs);
        for (size_t i = 0; i < inputs; ++i)
            for (const auto& h : calls[i]) requested[i].push_back({h.contig, uint64_t(h.start), uint64_t(h.end), uint64_t(h.target_length), h.strand == '-'});
        auto sequences = extract_regions(paths, requested, threads);
        s.stage("extraction", begin);
        begin = now();
        // Aligns the extracted DNA of every call to its profile anew.
        struct Record { size_t input, call; };
        std::vector<std::vector<Record>> records(genes.size());
        for (size_t i = 0; i < inputs; ++i) for (size_t c = 0; c < calls[i].size(); ++c) records[calls[i][c].gene].push_back({i, c});
        auto sequence_of = [&](const Record& r) -> const std::string& { return sequences[r.input][r.call]; };
        // Identical DNA of a marker is aligned once.
        std::vector<std::vector<size_t>> unique(genes.size());                 // records with DNA not seen before
        std::vector<std::vector<size_t>> alias(genes.size());                  // of every record: the record aligned for it
        double alignment_work = 0;
        for (uint32_t g = 0; g < genes.size(); ++g) {
            std::unordered_map<std::string, size_t> seen;
            size_t bases_of_gene = 0;
            for (size_t k = 0; k < records[g].size(); ++k) {
                const auto at = seen.emplace(sequence_of(records[g][k]), k);
                if (at.second) { unique[g].push_back(k); bases_of_gene += sequence_of(records[g][k]).size(); }
                alias[g].push_back(at.first->second);
            }
            alignment_work += double(int64_t(widths[g]) * int64_t(bases_of_gene));
        }
        const double align_budget = std::max(1.0, alignment_work / double(2 * threads));
        std::vector<Job> align_jobs;
        for (uint32_t g = 0; g < genes.size(); ++g) {
            // hmmalign fills its matrices (24 bytes per cell) about as fast as it
            // first touches them: sixteen sequences per process keep that small.
            size_t longest = 0;
            for (size_t k : unique[g]) longest = std::max(longest, sequence_of(records[g][k]).size());
            const auto batches = split_work(unique[g].size(), [&](size_t k) { return double(int64_t(widths[g]) * int64_t(sequence_of(records[g][unique[g][k]]).size())); },
                                            align_budget, double(16 * int64_t(widths[g]) * int64_t(longest)));
            for (size_t batch = 0; batch < batches.size(); ++batch) {
                const std::string tag = genes[g] + "_" + std::to_string(batch), path = out + "/alignments/" + tag + ".fna";
                std::string text; size_t largest = 0;
                for (size_t k = batches[batch].first; k < batches[batch].second; ++k) {
                    const auto& r = records[g][unique[g][k]];
                    text += '>'; text += labels[r.input]; text += '\n'; text += sequence_of(r); text += '\n';
                    largest = std::max(largest, sequence_of(r).size());
                }
                json::write_file(path, text);
                align_jobs.push_back({tag, g, path, align_memory(widths[g], int64_t(largest))});
            }
        }
        // Largest working sets first, so that the few wide profiles do not queue
        // behind one another at the end.
        std::stable_sort(align_jobs.begin(), align_jobs.end(), [](const Job& a, const Job& b) { return a.estimate > b.estimate; });
        std::vector<Stockholm> aligned(align_jobs.size());
        std::vector<int64_t> estimates;
        for (const auto& job : align_jobs) estimates.push_back(job.estimate);
        const double prepared = now();
        memory.run(estimates, [&](size_t j, double) {
            const auto& job = align_jobs[j];
            Command command;
            command.arguments = {o.hmmer + "/hmmalign", "--dna", "--outformat", "Stockholm", profile_path(job.gene), job.source};
            command.output = out + "/alignments/" + job.tag + ".sto"; command.errors = out + "/alignments/" + job.tag + ".log";
            command.exclusive = true; command.environment = process_environment; command.timeout = 600;
            s.spent(run_command(command));
            aligned[j] = read_stockholm(command.output);
            std::vector<std::string> ids, rows;
            read_fasta(job.source, ids, rows);
            if (aligned[j].sequences.size() != ids.size()) throw std::runtime_error("Profile alignment lost or added samples");
            for (const auto& id : ids) if (!aligned[j].sequences.count(id)) throw std::runtime_error("Profile alignment lost or added samples");
        }, threads);
        const double executed = now();
        // Per marker and label: the job that aligned it.
        std::vector<std::unordered_map<std::string, size_t>> evidence(genes.size());
        for (size_t j = 0; j < align_jobs.size(); ++j)
            for (const auto& item : aligned[j].sequences) evidence[align_jobs[j].gene][item.first] = j;
        std::vector<std::string> errors(genes.size());
        #pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
        for (uint32_t g = 0; g < genes.size(); ++g) {
            try {
                for (size_t k = 0; k < records[g].size(); ++k) {
                    const auto& r = records[g][k];
                    const auto& hit = calls[r.input][r.call];
                    const std::string& label = labels[records[g][alias[g][k]].input];
                    const auto& stockholm = aligned[evidence[g].at(label)];
                    // Every original residue and fixed profile column is validated;
                    // complete and partial markers keep the bases placed with posterior code 9 or *.
                    columns[r.input][g] = project_columns(stockholm.sequences.at(label), stockholm.posterior.at(label), stockholm.rf, sequence_of(r),
                                                          size_t(widths[g]), size_t(hit.hmm_start), size_t(hit.hmm_end), true);
                }
            } catch (const std::exception& error) { errors[g] = error.what(); }
        }
        for (uint32_t g = 0; g < genes.size(); ++g) if (!errors[g].empty()) throw std::runtime_error(genes[g] + ": " + errors[g]);
        alignment_detail.add("source", "hmmalign"); alignment_detail.add("prepare_seconds", prepared - begin);
        alignment_detail.add("execution_and_parse_seconds", executed - prepared); alignment_detail.add("column_projection_seconds", now() - executed);
    }
    // The alignment strings have served; the audit records do not hold them.
    for (auto* lists : {&found, &calls})
        for (auto& hits : *lists) for (auto& h : hits) { std::string().swap(h.aligned); std::string().swap(h.confident); }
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
    std::string alignment_digest;
    {
        std::string text;
        text.reserve(inputs * (profile_columns + 64));
        for (size_t i = 0; i < inputs; ++i) { text += '>'; text += labels[i]; text += '\n'; text += rows[i]; text += '\n'; }
        json::write_file(out + "/markers.fna", text);
        alignment_digest = sha256(text);
    }
    s.stage("alignment", begin);

    // Reliable first and second codon positions.
    begin = now();
    const LibraryPhases phases = library_phases(o.library);
    if (phases.phase.size() != profile_columns) throw std::runtime_error("Phases do not cover the profile columns");
    json::Value coding = json::Value::object();
    size_t selected_columns = 0;
    {
        const auto selected = select_codon_columns(rows, phases.phase, s.mask);
        std::string text;
        for (size_t i = 0; i < inputs; ++i) { text += '>'; text += labels[i]; text += '\n'; text += selected[i]; text += '\n'; }
        json::write_file(out + "/selected_markers.fna", text);
        selected_columns = selected[0].size();
        size_t mappable = 0;
        for (uint8_t p : phases.phase) mappable += p > 0;
        coding.add("positions", json::Value::list(std::vector<int>{1, 2})); coding.add("retain_unmapped", false);
        coding.add("rule", "Unanimous CDS phase among at least 2 complete reference CDSs; conflicts excluded");
        coding.add("full_columns", phases.phase.size()); coding.add("mappable_columns", mappable); coding.add("selected_columns", selected_columns);
        coding.add("phase_vector_sha256", sha256(phases.phase.data(), phases.phase.size()));
        coding.add("selected_alignment_sha256", sha256(text));
        json::Value markers = json::Value::array();
        for (const auto& m : phases.markers) {
            json::Value v = json::Value::object();
            v.add("gene", m.gene); v.add("start", m.start); v.add("stop", m.stop); v.add("references", m.references);
            v.add("reverse_reference_cds", m.reverse_reference_cds); v.add("mappable", m.mappable); v.add("phase12", m.phase12);
            v.add("phase3", m.phase3); v.add("conflicting", m.conflicting); v.add("insufficient_reference_support", m.insufficient_reference_support);
            markers.push(std::move(v));
        }
        coding.add("markers", std::move(markers));
        json::put(out + "/phase_summary.json", coding);
    }
    s.stage("codon_column_projection", begin);

    const double total = now() - started;
    s.summary.taxa = inputs; s.summary.profile_columns = profile_columns; s.summary.codon_columns = selected_columns;
    s.summary.complete_markers = full_calls; s.summary.partial_markers = partial_calls; s.summary.seconds = total;
    s.summary.alignment_sha256 = alignment_digest;
    json::Value metrics = json::Value::object();
    metrics.add("state", "complete"); metrics.add("seconds", total);
    json::Value timings = json::Value::object(), children = json::Value::object();
    for (size_t k = 0; k < s.times.size(); ++k) {
        timings.add(s.times[k].first, s.times[k].second);
        json::Value child = json::Value::object();
        child.add("user_seconds", s.usage[k].user_seconds); child.add("system_seconds", s.usage[k].system_seconds); child.add("minor_faults", s.usage[k].minor_faults);
        children.add(s.times[k].first, std::move(child));
    }
    metrics.add("timings", std::move(timings)); metrics.add("child_process_usage", std::move(children));
    metrics.add("taxa", inputs);
    uint64_t input_bytes = 0;
    for (const auto& path : paths) { std::error_code error; const auto size = fs::file_size(path, error); if (!error) input_bytes += size; }
    metrics.add("input_bytes", input_bytes); metrics.add("threads", threads); metrics.add("profile_library", o.library);
    {
        json::Value v = json::Value::object(), reference_bases = json::Value::object();
        v.add("reference_sequences", index_stats.reference_sequences); v.add("reference_occurrences", index_stats.reference_occurrences);
        v.add("index_bytes", index_stats.index_bytes); v.add("k", index_stats.k); v.add("span", index_stats.span); v.add("band", index_stats.band);
        v.add("minimum_nonoverlapping_seeds", index_stats.minimum_nonoverlapping_seeds); v.add("chance_chains_per_base", index_stats.chance_chains_per_base);
        for (size_t g = 0; g < genes.size(); ++g) reference_bases.add(genes[g], index_stats.reference_bases[g]);
        v.add("reference_bases", std::move(reference_bases));
        metrics.add("index", std::move(v));
    }
    uint64_t window_bases = 0;
    for (const auto& window : s.windows) window_bases += uint64_t(window.second.size);
    metrics.add("seed_windows", s.windows.size()); metrics.add("searched_unique_windows", unique_windows); metrics.add("window_bases", window_bases);
    metrics.add("scanned_bases", scanned_bases); metrics.add("fallback_assemblies", fallback_assemblies); metrics.add("fallback_jobs", fallback_jobs);
    metrics.add("fallback_marker_pairs", fallback_pairs); metrics.add("accepted_complete_markers", full_calls); metrics.add("partial_markers", partial_calls);
    metrics.add("profile_columns", profile_columns); metrics.add("columns", selected_columns); metrics.add("coding_sites", std::move(coding));
    {
        json::Value v = json::Value::object();
        v.add("first", o.seed); v.add("first_chance", o.seed_chance); v.add("second", o.sensitive_seed); v.add("second_chance", o.sensitive_seed_chance);
        if (o.search == "native") { v.add("last", o.fallback_seed); v.add("last_chance", o.fallback_seed_chance); v.add("last_loci", o.fallback_loci); }
        metrics.add("seeds", std::move(v));
    }
    metrics.add("search", o.search);
    if (o.search == "native") {
        json::Value list = json::Value::array();
        for (const auto& t : tiers) {
            json::Value v = json::Value::object();
            v.add("stage", t.stage); v.add("tasks", t.tasks); v.add("marker_pairs", t.marker_pairs); v.add("hits", t.hits); v.add("loci", t.loci);
            v.add("band_cells", t.band_cells); v.add("anchors", t.anchors); v.add("widened", t.widened); v.add("flank_searches", t.flank_searches);
            v.add("thread_seconds", t.thread_seconds);
            list.push(std::move(v));
        }
        metrics.add("native_search", std::move(list));
    }
    metrics.add("alignment_source", o.alignment); metrics.add("alignment_detail", std::move(alignment_detail));
    metrics.add("inference_uses_reference_tree", false); metrics.add("alignment_sha256", alignment_digest);
    metrics.add("note", "The fixed reference DNA/profile library is reusable; loading and indexing it is timed. Timing covers search, "
                        "alignment and codon projection; the audit records are written afterwards.");
    json::put(out + "/metrics.json", metrics);
    s.complete = true;
    return s.summary;
}

void MarkerStage::write_audit() {
    State& s = *state_;
    if (!s.complete) throw std::logic_error("The marker stage has not finished");
    const std::string& out = s.out;
    auto text_of = [&](const std::vector<std::vector<Hit>>& lists, bool call) {
        // One line per record keeps the files readable and small.
        std::string text = "{";
        for (size_t i = 0; i < lists.size(); ++i) {
            text += i ? ",\n" : "\n";
            text += json::dump(json::Value(s.labels[i])); text += ": [";
            for (size_t k = 0; k < lists[i].size(); ++k) { text += k ? ",\n  " : "\n  "; text += json::dump(s.record(lists[i][k], call)); }
            text += lists[i].empty() ? "]" : "\n]";
        }
        text += "\n}\n";
        return text;
    };
    json::write_file(out + "/calls.json", text_of(s.calls, true));
    // Recorded in an order that does not depend on how searches were batched.
    // (On the calling thread alone: the run has moved on to other stages.)
    for (size_t i = 0; i < s.found.size(); ++i)
        std::stable_sort(s.found[i].begin(), s.found[i].end(), [](const Hit& a, const Hit& b) {
            if (a.gene != b.gene) return a.gene < b.gene;
            if (a.contig != b.contig) return a.contig < b.contig;
            if (a.start != b.start) return a.start < b.start;
            if (a.end != b.end) return a.end < b.end;
            if (a.strand != b.strand) return a.strand < b.strand;
            const int source = std::string(source_name(a.source)).compare(source_name(b.source));
            if (source) return source < 0;
            return a.score > b.score;
        });
    json::write_file(out + "/hits.json", text_of(s.found, false));
    {
        json::Value jobs = json::Value::object();
        for (const auto& metric : s.job_metrics) {
            json::Value v = json::Value::object();
            v.add("start_seconds", metric.start_seconds); v.add("execution_seconds", metric.execution_seconds);
            jobs.add(metric.tag, std::move(v));
        }
        json::put(out + "/job_metrics.json", jobs);
    }
    {
        std::string text = "{";
        for (size_t k = 0; k < s.windows.size(); ++k) {
            const auto& w = s.windows[k].second;
            json::Value v = json::Value::object();
            v.add("sample", s.labels[w.input]); v.add("contig", w.contig); v.add("start", w.start); v.add("end", w.end); v.add("length", w.length);
            text += k ? ",\n" : "\n";
            text += json::dump(json::Value(s.windows[k].first)); text += ": "; text += json::dump(v);
        }
        text += "\n}\n";
        json::write_file(out + "/windows.json", text);
    }
}

}  // namespace rabbit_tree
