// rabbittree: a phylogenetic tree of bacterial assemblies that keeps the
// Sketch architecture.
//
//   FASTA -> BinDash Sketch -> threshold groups (one representative per group)
//         -> group subtrees from within-group distances (shared flank positions)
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
#include <cstdlib>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <thread>
#include <vector>
#include <omp.h>
#include <unistd.h>
#if defined(__linux__)
#include <sys/prctl.h>
#endif

namespace fs = std::filesystem;
using namespace rabbit_tree;
using Clock = std::chrono::steady_clock;

namespace {

struct Options {
    fs::path input, output, library;
    SampleInput input_kind = SampleInput::list_or_directory;
    std::string dnj;
    int threads = 128, refine_threads = 0;
    double dp_memory_gib = 24;
};

const char* const usage =
    "rabbittree -i genomes.list -o NEW_DIR [-t 128]\n"
    "rabbittree -i FASTA_DIR -o NEW_DIR [options]\n"
    "rabbittree --manifest taxa.tsv -o NEW_DIR [options]\n"
    "  At least four FASTA files, one assembly per file (plain or gzip).\n"
    "  -i, --input PATH         One FASTA path per line or a directory of FASTA files\n"
    "  -l, --list [FILE]        Explicit list mode, as in -l -i genomes.list or --list genomes.list\n"
    "  --manifest FILE          Tab-separated taxon/path table for custom leaf labels\n"
    "  -o, --output DIR         New directory for tree.nwk and metrics.json\n"
    "  -t, --threads N          Worker threads (128)\n"
    "  --dnj FILE               CCPhylo executable (default: ccphylo beside rabbittree or on PATH)\n"
    "  --dp-memory-gib X        Working-set budget for concurrent marker searches (24 GiB)\n"
    "  --refine-threads N       Threads of the likelihood refinement (default: min(threads, 64))\n"
    "  --library DIR            Marker library (default: markers/bac31 beside the executable)\n";

// Check the distance backend before spending time on FASTA and marker scans.
std::string find_dnj(const fs::path& sibling_dir, const std::string& requested) {
    const auto executable = [](const fs::path& file) {
        std::error_code ec;
        return fs::is_regular_file(file, ec) && access(file.c_str(), X_OK) == 0;
    };
    const fs::path name = requested.empty() ? "ccphylo" : requested;
    if (name.has_parent_path()) {
        if (executable(name)) return name.string();
    } else {
        if (requested.empty() && !sibling_dir.empty() && executable(sibling_dir / name))
            return (sibling_dir / name).string();
        if (const char* env = std::getenv("PATH")) {
            std::istringstream paths(env);
            std::string dir;
            while (std::getline(paths, dir, ':')) {
                const auto file = fs::path(dir.empty() ? "." : dir) / name;
                if (executable(file)) return file.string();
            }
        }
    }
    throw std::invalid_argument("Cannot find executable " + name.string() + ". Specify --dnj /path/to/ccphylo.");
}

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
        if (key == "--list" || key == "-l") {
            if (o.input_kind == SampleInput::manifest) throw std::invalid_argument("Cannot combine -l and --manifest");
            o.input_kind = SampleInput::list;
            if (i + 1 < argc && argv[i+1][0] != '-') {
                if (!o.input.empty()) throw std::invalid_argument("Specify only one input");
                o.input = argv[++i];
            }
            continue;
        }
        if (++i >= argc) throw std::invalid_argument("Missing argument for " + key);
        const std::string value = argv[i];
        if (key == "--manifest" || key == "--input" || key == "-i") {
            if (!o.input.empty()) throw std::invalid_argument("Specify only one input");
            if (key == "--manifest") {
                if (o.input_kind == SampleInput::list) throw std::invalid_argument("Cannot combine -l and --manifest");
                o.input_kind = SampleInput::manifest;
            }
            o.input = value;
        } else if (key == "--output" || key == "-o") o.output = value;
        else if (key == "--dnj") o.dnj = value;
        else if (key == "--library") o.library = value;
        else if (key == "--threads" || key == "-t") o.threads = integer(key, value);
        else if (key == "--refine-threads") o.refine_threads = integer(key, value);
        else if (key == "--dp-memory-gib") {
            size_t used = 0;
            try { o.dp_memory_gib = std::stod(value, &used); } catch (const std::exception&) { used = 0; }
            if (used != value.size() || value.empty()) throw std::invalid_argument("Invalid number for " + key + ": " + value);
        } else throw std::invalid_argument("Unknown option: " + key);
    }
    if (o.input.empty() || o.output.empty()) throw std::invalid_argument("Specify -i or --manifest, and -o. See --help.");
    if (o.threads < 1) throw std::invalid_argument("--threads must be positive");
    if (o.refine_threads < 0 || o.refine_threads > 1024)
        throw std::invalid_argument("Invalid refinement thread count");
    if (!std::isfinite(o.dp_memory_gib) || o.dp_memory_gib <= 0) throw std::invalid_argument("Positive finite DP memory budget required");
    std::error_code error;
    const fs::path self = fs::read_symlink("/proc/self/exe", error);
    if (o.library.empty()) o.library = (error ? fs::path(".") : self.parent_path()) / "markers" / "bac31";
    o.dnj = find_dnj(self.parent_path(), o.dnj);
    return o;
}

std::string read_text(const fs::path& path) { return json::read_file(path.string()); }
void write_text(const fs::path& path, const std::string& text) { json::write_file(path.string(), text); }
std::string with_newline(std::string text) { if (text.empty() || text.back() != '\n') text += '\n'; return text; }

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

int run(const Options& o) {
    const auto started = Clock::now();
    auto since = [](Clock::time_point from) { return std::chrono::duration<double>(Clock::now() - from).count(); };
    const int refine_threads = o.refine_threads ? o.refine_threads : std::min(o.threads, 64);
    const Samples samples = read_samples(o.input.string(), o.input_kind);
    const fs::path out = o.output;
    if (!fs::create_directory(out)) throw std::runtime_error("Output directory already exists: " + out.string());
    if (o.input_kind != SampleInput::manifest) {
        std::ofstream table(out / "samples.tsv");
        table << "taxon\tpath\n";
        for (size_t i = 0; i < samples.labels.size(); ++i)
            table << samples.labels[i] << '\t' << samples.paths[i] << '\n';
        table.close();
        if (!table) throw std::runtime_error("Cannot write samples.tsv");
    }
    SketchSettings sketch_settings;
    sketch_settings.dnj = o.dnj;
    sketch_settings.threads = o.threads;
    json::Value metrics = json::Value::object(), stages = json::Value::object();
    metrics.add("threads", o.threads); metrics.add("reference_tree_used", false); metrics.add("external_likelihood_program", false);
    auto mark_span = [&](const std::string& name, Clock::time_point begin, double seconds) {
        json::Value v = json::Value::object();
        v.add("start", std::chrono::duration<double>(begin - started).count()); v.add("seconds", seconds);
        stages.add(name, std::move(v));
    };
    auto mark = [&](const std::string& name, Clock::time_point begin) { mark_span(name, begin, since(begin)); };
    omp_set_num_threads(o.threads);
    SketchStage sketch(samples, sketch_settings, (out / "groups").string());

    const auto begin = Clock::now();
    const Grouping& grouping = sketch.partition();
    const uint32_t group_count = grouping.groups;
    const auto partition_end = Clock::now();
    // For a representative-heavy tree, give the first marker pass the
    // full team. Group distances can run alongside marker recovery and ML.
    const bool share_workers = group_count >= 4 && group_count >= grouping.largest_group &&
                               refine_threads < o.threads;
    Clock::time_point subtrees_begin, subtrees_end;
    Worker sketch_worker;
    auto start_subtrees = [&](int threads) {
        sketch_worker.start([&, threads] {
            subtrees_begin = Clock::now();
            omp_set_num_threads(threads);
            sketch.build_subtrees(group_count == 2, threads);
            // When subtree work overlaps refinement the main thread's
            // earlier trim may have preceded the release of the Sketch.
            if (share_workers) settle_freed_memory();
            subtrees_end = Clock::now();
        });
    };
    auto finish_subtrees = [&] {
        sketch_worker.finish();
        mark_span("sketch_partition", begin, std::chrono::duration<double>(partition_end - begin).count());
        mark_span("sketch_group_subtrees", subtrees_begin, std::chrono::duration<double>(subtrees_end - subtrees_begin).count());
        mark_span("sketch_groups_and_group_subtrees", begin, std::chrono::duration<double>(subtrees_end - begin).count());
    };
    if (!share_workers) start_subtrees(o.threads);
    std::vector<std::string> representatives, representative_paths;
    for (uint32_t i : grouping.representatives) { representatives.push_back(samples.labels[i]); representative_paths.push_back(samples.paths[i]); }

    std::unique_ptr<MarkerStage> markers;
    Worker marker_worker;
    Clock::time_point marker_begin;
    if (group_count > 2) {
        marker_begin = Clock::now();
        {
            std::string text = "taxon\tpath\n";
            for (size_t k = 0; k < representatives.size(); ++k) text += representatives[k] + '\t' + representative_paths[k] + '\n';
            write_text(out / "representatives.tsv", text);
        }
        MarkerSettings settings;
        settings.library = o.library.string();
        settings.threads = o.threads;
        settings.dp_memory_gib = o.dp_memory_gib;
        markers = std::make_unique<MarkerStage>(representatives, representative_paths, settings, (out / "pipeline").string());
        marker_worker.start([&] {
            omp_set_num_threads(o.threads);
            markers->run([&] {
                if (share_workers) start_subtrees(o.threads - refine_threads);
            });
        });
    }
    if (!share_workers) {
        try { finish_subtrees(); }
        catch (...) { marker_worker.wait(); throw; }
        if (marker_worker.started()) settle_freed_memory();
    }
    metrics.add("leaves", samples.labels.size()); metrics.add("sketch_groups", grouping.groups);
    metrics.add("groups_with_subtrees", grouping.groups_with_subtrees); metrics.add("largest_group", grouping.largest_group);

    if (group_count == 1) {
        write_text(out / "tree.nwk", read_text(out / "groups" / "tree.nwk"));
        metrics.add("route", "single_sketch_group");
    } else if (group_count == 2) {
        const auto tree_begin = Clock::now();
        write_text(out / "tree.nwk", read_text(sketch.tree((out / "sketch").string())));
        mark("two_sketch_groups_tree", tree_begin);
        metrics.add("route", "two_sketch_groups");
    } else {
        marker_worker.finish();
        mark("marker_extraction_and_codon_alignment_of_representatives", marker_begin);
        auto stage_begin = Clock::now();
        const fs::path protein = out / "protein_markers.faa";
        marker::Translation translation;
        {
            std::vector<std::string> rows;
            translation = marker::translate(markers->labels(), markers->rows(), markers->codon_mask(), rows);
            marker::write_rows(protein.string(), markers->labels(), rows);
        }
        mark("translation", stage_begin);
        markers.reset();
        stage_begin = Clock::now();
        fs::path tree = evidence_backbone(representatives, protein.string(), o.dnj, (out / "backbone").string(), o.threads);
        mark("representative_protein_dnj", stage_begin);
        metrics.add("route", "sketch_groups_protein_markers");
        {
            json::Value v = json::Value::object();
            v.add("taxa", translation.taxa); v.add("codons", translation.codons); v.add("missing_fraction", translation.missing_fraction);
            metrics.add("protein_alignment", std::move(v));
        }
        metrics.add("representatives", representatives.size());
        if (representatives.size() >= 4) {
            stage_begin = Clock::now();
            settle_freed_memory();   // of the Sketch and marker stages, before the likelihood messages are laid out
            const auto refined = ml::refine(protein.string(), tree.string(), (out / "refined.nwk").string(), refine_threads);
            omp_set_num_threads(o.threads);
            mark("native_lg_gamma_refinement_of_representatives", stage_begin);
            tree = out / "refined.nwk";
            metrics.add("refine_threads", refine_threads); metrics.add("refine_log_likelihood", refined.final_log_likelihood);
            metrics.add("refine_nni_log_likelihood", refined.nni_log_likelihood);
            metrics.add("refine_nni_accepted", refined.nni_accepted); metrics.add("refine_spr_accepted", refined.spr_accepted);
        }
        if (share_workers) finish_subtrees();
        stage_begin = Clock::now();
        const GroupTrees groups = read_group_trees((out / "groups" / "group_trees.tsv").string());
        size_t grafted = 0;
        write_text(out / "tree.nwk", with_newline(graft_groups(read_text(tree), groups, &grafted)));
        mark("graft_group_subtrees", stage_begin);
        metrics.add("grafted_groups", grafted);
    }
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
#if defined(__linux__)
            // /proc/self/exe would otherwise appear as "exe" in top's command column.
            prctl(PR_SET_NAME, "rabbittree", 0UL, 0UL, 0UL);
#endif
            rabbit_tree::search_nhmmer_batch(argv[2], argv[3], argv[4], argv[5]);
            return 0;
        }
        return run(options(argc, argv));
    }
    catch (const std::exception& error) { std::cerr << "rabbittree: " << error.what() << '\n'; return 1; }
}
