// rabbittree: a phylogenetic tree of bacterial assemblies that keeps the
// Sketch architecture.
//
//   FASTA -> BinDash Sketch -> threshold groups (one representative per group)
//         -> group subtrees from within-group distances (shared flank positions)
//         -> [--group-refine, experimental] DNA likelihood refinement of every
//            group subtree on its varying shared flank columns
//         -> DNJ over the representatives from amino-acid marker distances
//         -> native LG+Gamma4 likelihood refinement of the representative tree
//         -> group subtrees hung back at their representatives
//
// The Sketch stage always runs first and decides the grouping, the
// representatives and the route:
//
// * one Sketch group (all assemblies within the grouping threshold, e.g. one
//   species): the group subtree is the whole tree; no marker is extracted.
// * two Sketch groups: the two representatives form a cherry; everything is
//   Sketch distances (a marker tree of two lineages has nothing to resolve).
// * several Sketch groups: the 31 bacterial markers are extracted for the
//   representatives only (group members get their position from the group
//   subtree), translated to amino acids, and used for the representative tree.
//   Marker extraction and likelihood work therefore follow the number of Sketch
//   groups, not the number of assemblies. Marker extraction starts as soon as
//   the groups are known and overlaps the construction of the group subtrees.
//
// No reference tree or taxonomy is read and no external likelihood program is
// used. metrics.json records FASTA-to-tree wall time; the Sketch-group stage
// and the marker stage overlap, so their stage times do not add up to it.
#include "allocator.h"
#include "group_graft.h"
#include "json.h"
#include "marker_phase.h"
#include "marker_stage.h"
#include "nhmmer_search.h"
#include "ml_refine.h"
#include "sketch_stage.h"

#include <chrono>
#include <cmath>
#include <condition_variable>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <vector>
#include <omp.h>

namespace fs = std::filesystem;
using namespace rabbit_tree;
using Clock = std::chrono::steady_clock;

namespace {

struct Options {
    fs::path manifest, output, library;
    std::string dnj, hmmer, marker_search = rabbit_tree::has_nhmmer_kernel() ? "nhmmer-cpp" : "nhmmer", marker_alignment = "search", route = "auto";
    int threads = 128, refine_threads = 0, spr_radius = 4, spr_rounds = 8;
    double dp_memory_gib = 24;
    bool no_refine = false, group_refine = false;
};

const char* const usage =
    "rabbittree --manifest taxa.tsv --output NEW_DIR --dnj CCPHYLO [options]\n"
    "  --manifest FILE          Tab-separated table with taxon and path columns (at least four assemblies)\n"
    "  --output DIR             New output directory; the tree is DIR/tree.nwk, the record of the run DIR/metrics.json\n"
    "  --dnj FILE               CCPhylo executable (distance trees)\n"
    "  --hmmer DIR              HMMER bin directory for external nhmmer or hmmalign\n"
    "  --threads N              (128)\n"
    "  --marker-search nhmmer|nhmmer-cpp|native\n"
    "                           Embedded HMMER 3.4 search when linked (default), external nhmmer, or banded search\n"
    "  --marker-alignment search|hmmalign\n"
    "                           Profile alignment of the marker calls: as the profile search aligned its hits\n"
    "                           (default), or realigned by hmmalign\n"
    "  --dp-memory-gib X        Estimated working sets of concurrent profile searches and alignments (24). The widest\n"
    "                           profiles are limited by memory traffic rather than cores, so a larger budget mostly\n"
    "                           adds resident memory\n"
    "  --refine-threads N       Threads of the likelihood refinement (default: min(threads, 64))\n"
    "  --spr-radius N           Radius-limited SPR after NNI convergence; 0 = NNI only (4)\n"
    "  --spr-rounds N           (8)\n"
    "  --no-refine              Stop after the representative DNJ and grafting\n"
    "  --group-refine           Experimental: GTR+Gamma4 refinement of every Sketch group subtree (four or more\n"
    "                           members) on the varying shared flank columns\n"
    "  --route auto|sketch      sketch: no markers, Sketch distances between representatives (control)\n"
    "  --library DIR            Marker library (default: markers/bac31 beside the executable)\n";

Options options(int argc, char** argv) {
    Options o;
    auto integer = [](const std::string& key, const std::string& value) {
        size_t used = 0; int parsed = 0;
        try { parsed = std::stoi(value, &used); } catch (const std::exception&) { used = 0; }
        if (used != value.size() || value.empty()) throw std::invalid_argument("Invalid integer for " + key + ": " + value);
        return parsed;
    };
    for (int i = 1; i < argc; ++i) {
        const std::string key = argv[i];
        if (key == "--help" || key == "-h") { std::cout << usage; std::exit(0); }
        if (key == "--no-refine") { o.no_refine = true; continue; }
        if (key == "--group-refine") { o.group_refine = true; continue; }
        if (++i >= argc) throw std::invalid_argument("Missing argument for " + key);
        const std::string value = argv[i];
        if (key == "--manifest") o.manifest = value;
        else if (key == "--output") o.output = value;
        else if (key == "--dnj") o.dnj = value;
        else if (key == "--hmmer") o.hmmer = value;
        else if (key == "--library") o.library = value;
        else if (key == "--threads") o.threads = integer(key, value);
        else if (key == "--refine-threads") o.refine_threads = integer(key, value);
        else if (key == "--spr-radius") o.spr_radius = integer(key, value);
        else if (key == "--spr-rounds") o.spr_rounds = integer(key, value);
        else if (key == "--marker-search") o.marker_search = value;
        else if (key == "--marker-alignment") o.marker_alignment = value;
        else if (key == "--route") o.route = value;
        else if (key == "--dp-memory-gib") {
            size_t used = 0;
            try { o.dp_memory_gib = std::stod(value, &used); } catch (const std::exception&) { used = 0; }
            if (used != value.size() || value.empty()) throw std::invalid_argument("Invalid number for " + key + ": " + value);
        } else throw std::invalid_argument("Unknown option: " + key);
    }
    if (o.manifest.empty() || o.output.empty() || o.dnj.empty()) throw std::invalid_argument("--manifest, --output and --dnj are required. See --help.");
    if (o.threads < 1) throw std::invalid_argument("--threads must be positive");
    if (o.refine_threads < 0 || o.refine_threads > 1024 || o.spr_radius < 0 || o.spr_radius > 30 || o.spr_rounds < 0 || o.spr_rounds > 100)
        throw std::invalid_argument("Invalid refinement settings");
    if (!std::isfinite(o.dp_memory_gib) || o.dp_memory_gib <= 0) throw std::invalid_argument("Positive finite DP memory budget required");
    if (o.marker_search != "nhmmer" && o.marker_search != "native" && o.marker_search != "nhmmer-cpp")
        throw std::invalid_argument("--marker-search takes nhmmer, nhmmer-cpp or native");
    if (o.marker_search == "nhmmer-cpp" && !rabbit_tree::has_nhmmer_kernel())
        throw std::invalid_argument("--marker-search nhmmer-cpp requires a build with HMMER_SRC");
    if (o.marker_alignment != "search" && o.marker_alignment != "hmmalign") throw std::invalid_argument("--marker-alignment takes search or hmmalign");
    if (o.route != "auto" && o.route != "sketch") throw std::invalid_argument("--route takes auto or sketch");
    if (o.library.empty()) {
        std::error_code error;
        const fs::path self = fs::read_symlink("/proc/self/exe", error);
        o.library = (error ? fs::path(".") : self.parent_path()) / "markers" / "bac31";
    }
    return o;
}

std::string read_text(const fs::path& path) { return json::read_file(path.string()); }
void write_text(const fs::path& path, const std::string& text) { json::write_file(path.string(), text); }
std::string with_newline(std::string text) { if (text.empty() || text.back() != '\n') text += '\n'; return text; }

std::vector<std::string> split(const std::string& line, char separator) {
    std::vector<std::string> items;
    size_t begin = 0;
    for (;;) {
        const size_t end = line.find(separator, begin);
        items.push_back(line.substr(begin, end - begin));
        if (end == std::string::npos) return items;
        begin = end + 1;
    }
}

std::vector<std::vector<std::string>> read_table(const fs::path& path) {
    std::ifstream input(path);
    if (!input) throw std::runtime_error("Cannot read " + path.string());
    std::vector<std::vector<std::string>> rows;
    for (std::string line; std::getline(input, line);) rows.push_back(split(line, '\t'));
    return rows;
}

// A thread that is always joined, and the failure it ended with.
class Worker {
    std::thread thread_;
    std::exception_ptr error_;
public:
    template<class F> void start(F work) {
        thread_ = std::thread([this, work]() mutable { try { work(); } catch (...) { error_ = std::current_exception(); } });
    }
    bool started() const { return thread_.joinable(); }
    void wait() { if (thread_.joinable()) thread_.join(); }
    // Joins; a failure of the work is rethrown here, once.
    void finish() {
        wait();
        if (error_) { auto error = error_; error_ = nullptr; std::rethrow_exception(error); }
    }
    ~Worker() { wait(); }
};

struct GroupRefinement {
    size_t refined = 0, not_refined = 0;
    std::vector<std::pair<std::string, std::string>> failures;   // representative, error
    double gain = 0, seconds = 0;
    Clock::time_point began;
};

// Likelihood refinement of every group subtree on the varying core columns of its members.
//
// Reads groups/group_refine.tsv written by the Sketch stage and writes
// groups/group_trees_refined.tsv (same format as group_trees.tsv). Groups with
// fewer than `minimum_columns` varying columns, or whose refinement fails, keep
// their DNJ subtree; failures are reported, never silent.
GroupRefinement refine_groups(const fs::path& out, int threads, long minimum_columns = 64) {
    const fs::path groups = out / "groups";
    auto trees = read_table(groups / "group_trees.tsv");
    if (trees.empty()) throw std::runtime_error("Empty group tree table");
    const auto header = trees.front();
    trees.erase(trees.begin());
    auto strip = [](std::string text) { while (!text.empty() && text.back() == ';') text.pop_back(); return text; };
    struct Job { std::string group, rep; double constant, cost; int need; std::string tree, error; double gain = 0; bool done = false; };
    std::vector<Job> jobs;
    std::map<std::string, std::string> start_tree;
    for (const auto& row : trees) {
        if (row.size() != 3) throw std::runtime_error("Malformed group tree table");
        start_tree[row[0]] = strip(row[2]);
    }
    if (fs::exists(groups / "group_refine.tsv")) {
        auto table = read_table(groups / "group_refine.tsv");
        for (size_t r = 1; r < table.size(); ++r) {
            const auto& row = table[r];
            if (row.size() < 6) throw std::runtime_error("Malformed group refinement table");
            const long members = std::stol(row[2]), columns = std::stol(row[3]), variable = std::stol(row[4]), used = std::stol(row[5]);
            if (used < minimum_columns) continue;
            Job job;
            job.group = row[0]; job.rep = row[1];
            job.constant = double((columns - variable) * used) / double(variable);
            job.cost = double(members * used);
            job.need = int(std::max(1.0, std::min(32.0, std::ceil(double(members * used) / 2e6))));
            jobs.push_back(std::move(job));
        }
    }
    std::stable_sort(jobs.begin(), jobs.end(), [](const Job& a, const Job& b) { return a.cost > b.cost; });
    GroupRefinement result;
    result.began = Clock::now();
    std::mutex mutex;
    std::condition_variable freed;
    int free = threads;
    std::vector<std::thread> workers;
    for (auto& job : jobs) {
        job.need = std::min(job.need, threads);
        {
            std::unique_lock<std::mutex> lock(mutex);
            freed.wait(lock, [&] { return free >= job.need; });
            free -= job.need;
        }
        workers.emplace_back([&, &job = job] {
            const std::string stem = (groups / "groups" / ("g" + job.group)).string();
            try {
                write_text(stem + ".start.nwk", start_tree.at(job.rep) + ";\n");
                ml::RefineOptions o;
                o.alignment = stem + ".fna"; o.type = "dna"; o.tree = stem + ".start.nwk"; o.output = stem + ".ml.nwk"; o.report = stem + ".ml.json";
                o.threads = job.need; o.constant_sites = job.constant;
                if (fs::exists(stem + ".outside")) o.outside = stem + ".outside";
                std::ostream quiet(nullptr);
                const auto refined = ml::refine(o, quiet);
                std::string text = read_text(stem + ".ml.nwk");
                const char* blank = " \t\r\n\v\f";
                text.erase(0, text.find_first_not_of(blank));
                text.erase(text.find_last_not_of(blank) + 1);
                job.tree = strip(text);
                job.gain = refined.final_log_likelihood - refined.start_log_likelihood;
                job.done = true;
                for (const char* suffix : {".start.nwk", ".ml.nwk", ".ml.json", ".fna", ".outside"}) fs::remove(stem + suffix);
            } catch (const std::exception& error) {   // keep the DNJ subtree, say so
                job.error = std::string(error.what()).substr(0, 200);
            }
            { std::lock_guard<std::mutex> lock(mutex); free += job.need; }
            freed.notify_all();
        });
    }
    for (auto& worker : workers) worker.join();
    std::map<std::string, const Job*> refined;
    for (const auto& job : jobs) {
        if (job.done) { refined[job.rep] = &job; result.gain += job.gain; }
        else result.failures.emplace_back(job.rep, job.error);
    }
    std::string text = header[0];
    for (size_t k = 1; k < header.size(); ++k) text += '\t' + header[k];
    text += '\n';
    for (const auto& row : trees) {
        const auto found = refined.find(row[0]);
        text += row[0] + '\t' + row[1] + '\t' + (found == refined.end() ? strip(row[2]) : found->second->tree) + ";\n";
    }
    write_text(groups / "group_trees_refined.tsv", text);
    result.refined = refined.size(); result.not_refined = trees.size() - refined.size();
    result.seconds = std::chrono::duration<double>(Clock::now() - result.began).count();
    return result;
}

int run(const Options& o) {
    const auto started = Clock::now();
    auto since = [](Clock::time_point from) { return std::chrono::duration<double>(Clock::now() - from).count(); };
    const int refine_threads = o.refine_threads ? o.refine_threads : std::min(o.threads, 64);
    const Samples samples = read_samples(o.manifest.string());
    const fs::path out = o.output;
    if (!fs::create_directory(out)) throw std::runtime_error("Output directory already exists: " + out.string());
    SketchSettings sketch_settings;
    sketch_settings.dnj = o.dnj; sketch_settings.threads = o.threads; sketch_settings.group_alignments = o.group_refine;
    json::Value metrics = json::Value::object(), stages = json::Value::object();
    metrics.add("threads", o.threads); metrics.add("reference_tree_used", false); metrics.add("external_likelihood_program", false);
    auto mark_span = [&](const std::string& name, Clock::time_point begin, double seconds) {
        json::Value v = json::Value::object();
        v.add("start", std::chrono::duration<double>(begin - started).count()); v.add("seconds", seconds);
        stages.add(name, std::move(v));
    };
    auto mark = [&](const std::string& name, Clock::time_point begin) { mark_span(name, begin, since(begin)); };
    omp_set_num_threads(o.threads);
    fs::path final_tree;
    SketchStage sketch(samples, sketch_settings, (out / "groups").string());

    if (o.route == "sketch") {
        const auto begin = Clock::now();
        const Grouping& grouping = sketch.groups([](const Grouping&) { return true; });
        final_tree = sketch.tree((out / "sketch").string());
        mark("sketch_hierarchical_tree", begin);
        metrics.add("route", "sketch_only"); metrics.add("leaves", samples.labels.size()); metrics.add("sketch_groups", grouping.groups);
    } else {
        const auto begin = Clock::now();
        // The groups are known long before their subtrees are built.
        std::mutex mutex;
        std::condition_variable announced;
        bool known = false;
        Grouping grouping;
        Worker sketch_worker;
        sketch_worker.start([&] {
            omp_set_num_threads(o.threads);
            struct Announce {   // also when the stage fails before it knows the groups
                std::mutex& mutex; std::condition_variable& announced; bool& known;
                ~Announce() { { std::lock_guard<std::mutex> lock(mutex); known = true; } announced.notify_all(); }
            } announce{mutex, announced, known};
            sketch.groups([&](const Grouping& g) {
                { std::lock_guard<std::mutex> lock(mutex); grouping = g; known = true; }
                announced.notify_all();
                return g.groups == 2;   // two groups: their tree comes from the sketches
            });
        });
        { std::unique_lock<std::mutex> lock(mutex); announced.wait(lock, [&] { return known; }); }
        const uint32_t group_count = grouping.groups;
        if (!group_count) {   // the stage failed; it says why
            sketch_worker.finish();
            throw std::runtime_error("The Sketch stage ended without groups");
        }
        std::vector<std::string> representatives, representative_paths;
        for (uint32_t i : grouping.representatives) { representatives.push_back(samples.labels[i]); representative_paths.push_back(samples.paths[i]); }

        std::unique_ptr<MarkerStage> markers;
        std::ofstream markers_log;
        Worker marker_worker, audit_worker, group_refine_worker;
        Clock::time_point marker_begin;
        if (group_count > 2) {
            if (o.hmmer.empty() && (o.marker_search == "nhmmer" || o.marker_alignment == "hmmalign")) {
                sketch_worker.wait();
                throw std::runtime_error("--hmmer is required: the input spans several Sketch groups");
            }
            marker_begin = Clock::now();
            {
                std::string text = "taxon\tpath\n";
                for (size_t k = 0; k < representatives.size(); ++k) text += representatives[k] + '\t' + representative_paths[k] + '\n';
                write_text(out / "representatives.tsv", text);
            }
            MarkerSettings settings;
            settings.library = o.library.string(); settings.hmmer = o.hmmer; settings.search = o.marker_search; settings.alignment = o.marker_alignment;
            settings.threads = o.threads; settings.dp_memory_gib = o.dp_memory_gib;
            markers_log.open(out / "markers.log");
            markers.reset(new MarkerStage(representatives, representative_paths, settings, (out / "pipeline").string(), markers_log));
            marker_worker.start([&] { omp_set_num_threads(o.threads); markers->run(); });
        }
        try { sketch_worker.finish(); }
        catch (...) { marker_worker.wait(); throw; }
        mark("sketch_groups_and_group_subtrees", begin);
        metrics.add("leaves", samples.labels.size()); metrics.add("sketch_groups", grouping.groups);
        metrics.add("groups_with_subtrees", grouping.groups_with_subtrees); metrics.add("largest_group", grouping.largest_group);

        GroupRefinement group_refinement;
        if (group_count != 2 && o.group_refine)   // overlaps the marker stage when there are several groups
            group_refine_worker.start([&] { group_refinement = refine_groups(out, o.threads); });
        // The refined group trees, when they were asked for.
        auto join_group_refinement = [&]() -> fs::path {
            if (!group_refine_worker.started()) return {};
            group_refine_worker.finish();
            mark_span("group_likelihood_refinement", group_refinement.began, group_refinement.seconds);
            json::Value v = json::Value::object(), failures = json::Value::array();
            for (const auto& failure : group_refinement.failures) {
                json::Value f = json::Value::object();
                f.add("representative", failure.first); f.add("error", failure.second);
                failures.push(std::move(f));
            }
            v.add("groups_refined", group_refinement.refined); v.add("groups_not_refined", group_refinement.not_refined);
            v.add("refine_failures", std::move(failures)); v.add("total_log_likelihood_gain", group_refinement.gain);
            metrics.add("group_refinement", std::move(v));
            if (!group_refinement.failures.empty())
                std::cerr << "warning: " << group_refinement.failures.size() << " group refinements failed; DNJ subtrees kept\n";
            return out / "groups" / "group_trees_refined.tsv";
        };

        if (group_count == 1) {
            const fs::path refined_groups = join_group_refinement();
            final_tree = out / "groups" / "tree.nwk";
            if (!refined_groups.empty()) {
                const GroupTrees trees = read_group_trees(refined_groups.string());
                write_text(out / "groups" / "tree_refined.nwk", trees.newick.at(trees.representatives.at(0)) + ";\n");
                final_tree = out / "groups" / "tree_refined.nwk";
            }
            metrics.add("route", "single_sketch_group");
        } else if (group_count == 2) {
            const auto tree_begin = Clock::now();
            final_tree = sketch.tree((out / "sketch").string());
            mark("two_sketch_groups_tree", tree_begin);
            metrics.add("route", "two_sketch_groups");
        } else {
            try { marker_worker.finish(); }
            catch (const std::exception& error) { throw std::runtime_error(std::string("marker stage: ") + error.what() + ". See " + (out / "markers.log").string()); }
            mark("marker_extraction_and_codon_alignment_of_representatives", marker_begin);
            // The alignment is complete; its audit records are written beside the stages that follow.
            audit_worker.start([&] { markers->write_audit(); });
            auto stage_begin = Clock::now();
            const fs::path protein = out / "protein_markers.faa";
            marker::Translation translation;
            {
                std::vector<std::string> rows;
                translation = marker::translate(markers->labels(), markers->rows(), markers->codon_mask(), rows);
                marker::write_rows(protein.string(), markers->labels(), rows);
            }
            mark("translation", stage_begin);
            stage_begin = Clock::now();
            fs::path tree = evidence_backbone(representatives, protein.string(), true, o.dnj, (out / "backbone").string(), o.threads);
            mark("representative_protein_dnj", stage_begin);
            metrics.add("route", "sketch_groups_protein_markers");
            {
                json::Value v = json::Value::object();
                v.add("taxa", translation.taxa); v.add("codons", translation.codons); v.add("missing_fraction", translation.missing_fraction);
                metrics.add("protein_alignment", std::move(v));
            }
            metrics.add("representatives", representatives.size());
            if (!o.no_refine && representatives.size() >= 4) {
                stage_begin = Clock::now();
                settle_freed_memory();   // of the Sketch and marker stages, before the likelihood messages are laid out
                ml::RefineOptions r;
                r.alignment = protein.string(); r.type = "protein"; r.tree = tree.string(); r.output = (out / "refined.nwk").string();
                r.report = (out / "refine.json").string(); r.threads = refine_threads; r.checkpoint = (out / "refined_nni.nwk").string();
                if (o.spr_radius > 0) { r.spr_radius = o.spr_radius; r.spr_rounds = o.spr_rounds; }
                std::ofstream log(out / "refine.log");
                const auto refined = ml::refine(r, log);
                omp_set_num_threads(o.threads);
                mark("native_lg_gamma_refinement_of_representatives", stage_begin);
                tree = out / "refined.nwk";
                metrics.add("refine_threads", refine_threads); metrics.add("refine_log_likelihood", refined.final_log_likelihood);
                metrics.add("refine_nni_log_likelihood", refined.nni_log_likelihood);
                metrics.add("refine_nni_accepted", refined.nni_accepted); metrics.add("refine_spr_accepted", refined.spr_accepted);
            }
            const fs::path refined_groups = join_group_refinement();
            stage_begin = Clock::now();
            const GroupTrees groups = read_group_trees((refined_groups.empty() ? out / "groups" / "group_trees.tsv" : refined_groups).string());
            size_t grafted = 0;
            write_text(out / "grafted.nwk", with_newline(graft_groups(read_text(tree), groups, &grafted)));
            if (fs::exists(out / "refined_nni.nwk"))   // the NNI-stage tree of the same run, for paired comparison
                write_text(out / "tree_nni_stage.nwk", with_newline(graft_groups(read_text(out / "refined_nni.nwk"), groups)));
            mark("graft_group_subtrees", stage_begin);
            metrics.add("grafted_groups", grafted);
            final_tree = out / "grafted.nwk";
            try { audit_worker.finish(); }
            catch (const std::exception& error) { throw std::runtime_error(std::string("marker audit records: ") + error.what()); }
        }
    }
    write_text(out / "tree.nwk", read_text(final_tree));
    metrics.add("fasta_to_tree_seconds", since(started));
    metrics.add("stages", std::move(stages));
    json::put((out / "metrics.json").string(), metrics);
    std::cout << json::dump(metrics) << std::endl;
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    rabbit_tree::settle_allocator();
    try {
        if (argc == 6 && std::string_view(argv[1]) == "--nhmmer-batch") {
            rabbit_tree::search_nhmmer_batch(argv[2], argv[3], argv[4], std::string_view(argv[5]) == "-" ? nullptr : argv[5]);
            return 0;
        }
        return run(options(argc, argv));
    }
    catch (const std::exception& error) { std::cerr << "rabbittree: " << error.what() << '\n'; return 1; }
}
