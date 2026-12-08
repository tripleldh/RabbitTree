#include "allocator.h"
#include "alignment_evidence.h"
#include "backbone_selection.h"
#include "group_alignment.h"
#include "group_trees.h"
#include "placement.h"
#include "sketch_store.h"

#include <array>
#include <charconv>
#include <cerrno>
#include <chrono>
#include <cstring>
#include <numeric>
#include <filesystem>
#include <fcntl.h>
#include <set>
#include <spawn.h>
#include <sys/wait.h>
#include <unistd.h>

extern char** environ;
namespace fs = std::filesystem;
using namespace rabbit_tree;

struct Options {
    fs::path manifest, output, evidence, components_file;
    std::string dnj = "ccphylo", mode = "backbone", model = "mash", rule = "budget", evidence_type = "protein",
                group_resolution = "none", stage = "all";
    int threads = 1, k = 19;
    bool group_alignments = false;
    uint32_t bins = 16384, budget = 2000;
    uint64_t hash_seed = 42, selection_seed = 20261202;
    double threshold = .05;
};

template<class T> T integer(const std::string& value) {
    T parsed{};
    auto end = value.data() + value.size();
    auto result = std::from_chars(value.data(), end, parsed);
    if (result.ec != std::errc{} || result.ptr != end) throw std::invalid_argument("Invalid integer: " + value);
    return parsed;
}

Options options(int argc, char** argv) {
    Options o;
    for (int i = 1; i < argc; ++i) {
        std::string key = argv[i];
        if (key == "--help" || key == "-h") {
            std::cout << "rabbittree --samples taxa.tsv --output NEW_DIR [--dnj ccphylo] [--threads N]\n"
                "  --distance-model mash|flanks|flanks-core|auto  BinDash or nucleotide flank distances;\n"
                "                                auto = flanks-core when all assemblies form one Sketch group, else mash\n"
                "  --mode backbone|full-dnj      Balanced backbone and placement (default) or full DNJ\n"
                "  --backbone-size N             Backbone budget (default 2000)\n"
                "  --backbone-rule budget|cover  cover: at least one backbone sample per Sketch group,\n"
                "                                backbone = max(backbone-size, groups), also below the budget\n"
                "  --evidence-alignment FASTA    Aligned markers in manifest order; their p-distances replace\n"
                "                                Sketch distances for backbone DNJ and placement only\n"
                "  --evidence-type protein|dna   Alphabet of the evidence alignment (default protein)\n"
                "  --group-resolution none|flanks-core|mash  Hierarchical tree: the backbone is exactly one\n"
                "                                representative per Sketch group; every group with several\n"
                "                                members gets its own subtree from within-group distances,\n"
                "                                rooted by the nearest outside representative, and is hung at\n"
                "                                its representative (default none)\n"
                "  --stage all|groups|backbone   groups: stop after grouping and group subtrees (writes\n"
                "                                components.tsv at once); backbone: representative DNJ only,\n"
                "                                from --components-file and --evidence-alignment, no FASTA read\n"
                "  --components-file FILE        components.tsv of an earlier --stage groups run\n"
                "  --group-alignments 0|1        With --group-resolution flanks-core: also write, per group of\n"
                "                                four or more members, the varying core columns (groups/g<id>.fna)\n"
                "                                and the outside distances (g<id>.outside) for likelihood\n"
                "                                refinement, plus group_refine.tsv (default 0)\n"
                "  --k N --bins N --hash-seed N  BinDash parameters (19, 16384, 42)\n"
                "  --cluster-threshold D --selection-seed N  Grouping and selection (0.05, 20261202)\n";
            std::exit(0);
        }
        if (++i >= argc) throw std::invalid_argument("Missing argument for " + key);
        std::string value = argv[i];
        if (key == "--samples") o.manifest = value;
        else if (key == "--output") o.output = value;
        else if (key == "--dnj") o.dnj = value;
        else if (key == "--threads") o.threads = integer<int>(value);
        else if (key == "--k") o.k = integer<int>(value);
        else if (key == "--bins") o.bins = integer<uint32_t>(value);
        else if (key == "--backbone-size") o.budget = integer<uint32_t>(value);
        else if (key == "--hash-seed") o.hash_seed = integer<uint64_t>(value);
        else if (key == "--selection-seed") o.selection_seed = integer<uint64_t>(value);
        else if (key == "--distance-model") o.model = value;
        else if (key == "--mode") o.mode = value;
        else if (key == "--backbone-rule") o.rule = value;
        else if (key == "--evidence-alignment") o.evidence = value;
        else if (key == "--evidence-type") o.evidence_type = value;
        else if (key == "--group-resolution") o.group_resolution = value;
        else if (key == "--stage") o.stage = value;
        else if (key == "--components-file") o.components_file = value;
        else if (key == "--group-alignments") {
            const int flag = integer<int>(value);
            if (flag != 0 && flag != 1) throw std::invalid_argument("--group-alignments takes 0 or 1");
            o.group_alignments = flag == 1;
        }
        else if (key == "--cluster-threshold") {
            size_t count = 0;
            o.threshold = std::stod(value, &count);
            if (count != value.size()) throw std::invalid_argument("Invalid threshold: " + value);
        } else throw std::invalid_argument("Unknown option: " + key);
    }
    if (o.manifest.empty() || o.output.empty() || o.dnj.empty() || o.threads < 1 || o.k < 1 || o.k > 32 ||
        o.bins < 64 || o.bins % 64 || o.budget < 4 || !std::isfinite(o.threshold) ||
        o.threshold < 0 || o.threshold > 1 ||
        (o.mode != "full-dnj" && o.mode != "backbone") || (o.rule != "budget" && o.rule != "cover") ||
        (o.evidence_type != "protein" && o.evidence_type != "dna") ||
        (!o.evidence.empty() && o.model != "mash") ||
        (o.group_resolution != "none" && o.group_resolution != "flanks-core" && o.group_resolution != "mash") ||
        (o.stage != "all" && o.stage != "groups" && o.stage != "backbone") ||
        (o.group_resolution != "none" && o.model != "mash") ||
        (o.stage != "all" && o.group_resolution == "none") ||
        (o.stage == "backbone" && (o.components_file.empty() || o.evidence.empty())) ||
        (o.stage != "backbone" && !o.components_file.empty()) ||
        (o.group_alignments && o.group_resolution != "flanks-core") ||
        (o.model != "mash" && o.model != "flanks" && o.model != "flanks-core" && o.model != "auto"))
        throw std::invalid_argument("Invalid configuration. See --help.");
    return o;
}

std::vector<std::string> fields(std::string line) {
    if (!line.empty() && line.back() == '\r') line.pop_back();
    std::vector<std::string> items;
    size_t begin = 0;
    for (;;) {
        const auto end = line.find('\t', begin);
        items.push_back(line.substr(begin, end - begin));
        if (end == std::string::npos) return items;
        begin = end + 1;
    }
}

struct Samples { std::vector<std::string> paths, labels; };

Samples read_samples(const fs::path& manifest) {
    std::ifstream input(manifest);
    std::string line;
    if (!std::getline(input, line)) throw std::runtime_error("Cannot read manifest: " + manifest.string());
    auto header = fields(line);
    auto column = [&](const std::string& key) -> size_t {
        auto it = std::find(header.begin(), header.end(), key);
        if (it == header.end()) throw std::runtime_error("Missing manifest column: " + key);
        return size_t(it - header.begin());
    };
    const size_t name_col = column("taxon"), path_col = column("path");
    Samples data;
    std::set<std::string> unique;
    while (std::getline(input, line)) {
        if (line.empty() || line == "\r") continue;
        auto row = fields(line);
        if (std::max(name_col, path_col) >= row.size()) throw std::runtime_error("Truncated manifest row");
        const auto& name = row[name_col];
        if (name.empty() || !unique.insert(name).second || !std::all_of(name.begin(), name.end(),
            [](unsigned char c) { return std::isalnum(c) || c == '_' || c == '-' || c == '.'; }))
            throw std::runtime_error("Invalid or duplicate sample label: " + name);
        if (row[path_col].empty()) throw std::runtime_error("Missing FASTA path for " + name);
        data.labels.push_back(name);
        data.paths.push_back(fs::canonical(manifest.parent_path() / row[path_col]).string());
    }
    if (!input.eof() || data.labels.size() < 4 || data.labels.size() > INT_MAX)
        throw std::runtime_error("Expected at least four assemblies and a readable manifest");
    return data;
}

void dnj(const Options& o, const fs::path& matrix, const fs::path& tree, const fs::path& log, int threads) {
    std::vector<std::string> args{o.dnj, "tree", "-m", "dnj", "-t", std::to_string(threads),
                                  "-i", matrix.string(), "-o", tree.string()};
    std::vector<char*> argv;
    for (auto& s : args) argv.push_back(s.data());
    argv.push_back(nullptr);
    posix_spawn_file_actions_t actions;
    if (posix_spawn_file_actions_init(&actions)) throw std::runtime_error("Cannot prepare DNJ process");
    int err = posix_spawn_file_actions_addopen(&actions, STDOUT_FILENO, log.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644);
    if (!err) err = posix_spawn_file_actions_adddup2(&actions, STDOUT_FILENO, STDERR_FILENO);
    pid_t pid;
    if (!err) err = posix_spawnp(&pid, argv[0], &actions, nullptr, argv.data(), environ);
    posix_spawn_file_actions_destroy(&actions);
    if (err) throw std::runtime_error("Cannot start " + o.dnj + ": " + std::strerror(err));
    int status;
    pid_t waited;
    do { waited = waitpid(pid, &status, 0); } while (waited < 0 && errno == EINTR);
    if (waited != pid || !WIFEXITED(status) || WEXITSTATUS(status))
        throw std::runtime_error("DNJ failed. See " + log.string());
}

// components.tsv: index, taxon, component, backbone. Order must follow the manifest.
std::vector<uint32_t> read_components(const fs::path& file, const std::vector<std::string>& labels) {
    std::ifstream input(file);
    std::string line;
    if (!std::getline(input, line)) throw std::runtime_error("Cannot read components file: " + file.string());
    std::vector<uint32_t> components;
    while (std::getline(input, line)) {
        if (line.empty() || line == "\r") continue;
        const auto row = fields(line);
        if (row.size() < 3 || components.size() >= labels.size() || row[1] != labels[components.size()])
            throw std::runtime_error("Components file does not match the sample manifest order");
        components.push_back(integer<uint32_t>(row[2]));
    }
    if (components.size() != labels.size()) throw std::runtime_error("Components file does not cover every sample");
    return components;
}

void dnj(const Options& o, const fs::path& matrix, const fs::path& tree) {
    dnj(o, matrix, tree, o.output / "dnj.log", o.threads);
}

void check_leaves(const BackboneTree& tree, const std::vector<std::string>& labels) {
    if (tree.tips.size() != labels.size()) throw std::runtime_error("Unexpected tree leaf count");
    for (const auto& name : labels) if (!tree.tips.count(name))
        throw std::runtime_error("Missing tree leaf: " + name);
}

void run(const Options& o) {
    using Clock = std::chrono::steady_clock;
    const auto start = Clock::now();
    auto previous = start;
    std::map<std::string, double> phases;
    auto record = [&](const std::string& name) {
        const auto now = Clock::now();
        phases[name] = std::chrono::duration<double>(now - previous).count();
        previous = now;
    };
    auto data = read_samples(o.manifest);
    if (!fs::create_directories(o.output)) throw std::runtime_error("Output directory already exists");
    const uint32_t n = uint32_t(data.labels.size());
    const bool automatic = o.model == "auto";
    bool flank_model = o.model == "flanks" || o.model == "flanks-core";
    const bool indexed = o.mode == "backbone" || flank_model || automatic;
    std::unique_ptr<AlignmentEvidence> evidence_rows;
    if (!o.evidence.empty())
        evidence_rows = std::make_unique<AlignmentEvidence>(
            AlignmentEvidence::read(o.evidence.string(), data.labels, o.evidence_type == "protein"));
    auto store = std::make_unique<SketchStore>(o.bins, o.k, o.hash_seed);
    record("input_validation");
    store->build(data.paths, data.labels, o.threads, indexed);
    record("sketch_and_index");
    std::vector<uint32_t> components;
    if (indexed) {
        components = store->components(o.threshold, o.threads, "components", false);
        store->release_index(o.threads);
        record("indexed_grouping_and_release");
    }
    uint32_t groups = 0;
    if (!components.empty()) groups = *std::max_element(components.begin(), components.end()) + 1;
    // One Sketch group means every assembly is a close relative of another:
    // the automatic model then switches to shared flank positions.
    if (automatic && groups == 1) flank_model = true;
    const std::string model = automatic ? (flank_model ? "flanks-core" : "mash") : o.model;
    if (flank_model) {
        store->build_flanks(components, o.threshold, o.threads, model == "flanks-core");
        record("flank_sketch");
    }
    std::vector<uint32_t> backbone, all(n), queries;
    std::iota(all.begin(), all.end(), 0);
    // The cover rule keeps the Sketch grouping in charge of the backbone even
    // for inputs below the budget: every group contributes a representative.
    const uint32_t target = o.rule == "cover" ? std::min(n, std::max(o.budget, groups)) : o.budget;
    if (o.mode == "full-dnj" || (o.rule == "budget" && n <= o.budget) || target >= n) backbone = all;
    else backbone = balanced_backbone(components, target, o.selection_seed);
    std::set_difference(all.begin(), all.end(), backbone.begin(), backbone.end(), std::back_inserter(queries));
    std::vector<std::string> backbone_names;
    for (auto i : backbone) backbone_names.push_back(data.labels[i]);
    record("balanced_selection");
    const auto matrix = o.output / "distances.phy", pending = o.output / "tree.pending.nwk";
    if (evidence_rows) evidence_rows->matrix(matrix.string(), backbone, data.labels, o.threads);
    else store->matrix(matrix.string(), backbone, o.threads);
    record("backbone_distances_and_phylip");
    const auto backbone_file = queries.empty() ? pending : o.output / "backbone.nwk";
    dnj(o, matrix, backbone_file);
    record("dnj");
    auto tree = BackboneTree::read(backbone_file.string());
    check_leaves(tree, backbone_names);
    if (!queries.empty()) {
        std::vector<int> tips;
        for (auto& name : backbone_names) tips.push_back(tree.tips.at(name));
        std::vector<Placement> placements(queries.size());
        std::vector<std::exception_ptr> errors(queries.size());
        const int workers = std::min<int>(o.threads, queries.size());
        #pragma omp parallel num_threads(workers)
        {
            std::vector<double> distances(backbone.size());
            PlacementScratch scratch;
            #pragma omp for schedule(dynamic)
            for (size_t i = 0; i < queries.size(); ++i) {
                try {
                    for (size_t j = 0; j < backbone.size(); ++j)
                        distances[j] = evidence_rows ? evidence_rows->distance(queries[i], backbone[j])
                                                     : store->distance(queries[i], backbone[j]);
                    placements[i] = scratch.fit(tree, tips, distances);
                } catch (...) { errors[i] = std::current_exception(); }
            }
        }
        for (const auto& error : errors) if (error) std::rethrow_exception(error);
        record("query_distances_and_placement");
        std::vector<std::string> query_names;
        for (auto i : queries) query_names.push_back(data.labels[i]);
        tree.attach(placements, query_names);
        tree.write(pending.string());
        check_leaves(BackboneTree::read(pending.string()), data.labels);
    }
    if (!components.empty()) {
        std::ofstream groups_file(o.output / "components.tsv");
        groups_file << "index\ttaxon\tcomponent\tbackbone\n";
        std::vector<char> chosen(n, 0);
        for (auto i : backbone) chosen[i] = 1;
        for (uint32_t i = 0; i < n; ++i)
            groups_file << i << '\t' << data.labels[i] << '\t' << components[i] << '\t' << int(chosen[i]) << '\n';
        if (!groups_file) throw std::runtime_error("Cannot write Sketch groups");
    }
    const auto evidence = store->flank_stats();
    store.reset();
    fs::rename(pending, o.output / "tree.nwk");
    record("validation_and_output");
    std::ofstream report(o.output / "summary.json");
    report << std::setprecision(12) << "{\n  \"state\":\"complete\",\"sketch_method\":\"BinDash\","
           << "\"distance_model\":\"" << model << "\",\"distance_model_requested\":\"" << o.model << "\",\"selection\":\"" << (o.mode == "backbone" ? "balanced" : "all") << "\","
           << "\"index_built\":" << (indexed ? "true" : "false") << ",\"threads\":" << o.threads
           << ",\"k\":" << o.k << ",\"bins\":" << o.bins << ",\"hash_seed\":" << o.hash_seed
           << ",\"selection_seed\":" << o.selection_seed << ",\"threshold\":" << o.threshold
           << ",\"validated_leaves\":" << n << ",\"backbone\":" << backbone.size()
           << ",\"placed\":" << queries.size() << ",\"sketch_groups\":" << groups
           << ",\"backbone_rule\":\"" << o.rule << "\",\"tree_distances\":\""
           << (evidence_rows ? o.evidence_type + "_alignment_p_distance" : std::string("sketch")) << "\""
           << ",\"pipeline_seconds\":"
           << std::chrono::duration<double>(Clock::now() - start).count() << ",\n  \"phases_seconds\":{";
    bool first = true;
    for (auto& p : phases) { report << (first ? "" : ",") << '"' << p.first << "\":" << p.second; first = false; }
    report << "}";
    if (flank_model) {
        report << ",\n  \"flank_evidence\":{";
        first = true;
        for (auto& item : evidence) { report << (first ? "" : ",") << '"' << item.first << "\":" << item.second; first = false; }
        report << "}";
    }
    report << "\n}\n";
    report.close();
    if (!report) throw std::runtime_error("Cannot write run summary");
}

// Hierarchical route: Sketch groups -> one representative per group -> DNJ on the
// representatives -> group subtrees hung at their representatives.
void run_hierarchical(const Options& o) {
    using Clock = std::chrono::steady_clock;
    const auto start = Clock::now();
    auto previous = start;
    std::map<std::string, double> phases;
    auto record = [&](const std::string& name) {
        const auto now = Clock::now();
        phases[name] = std::chrono::duration<double>(now - previous).count();
        previous = now;
    };
    auto data = read_samples(o.manifest);
    if (!fs::create_directories(o.output)) throw std::runtime_error("Output directory already exists");
    const uint32_t n = uint32_t(data.labels.size());
    const bool backbone_only = o.stage == "backbone", groups_only = o.stage == "groups";
    const bool flanks = o.group_resolution == "flanks-core";
    record("input_validation");
    std::unique_ptr<SketchStore> store;
    std::vector<uint32_t> components;
    if (backbone_only) {
        components = read_components(o.components_file, data.labels);
        record("components_from_file");
    } else {
        store = std::make_unique<SketchStore>(o.bins, o.k, o.hash_seed);
        store->build(data.paths, data.labels, o.threads, true);
        record("sketch_and_index");
        components = store->components(o.threshold, o.threads, "components", false);
        store->release_index(o.threads);
        record("indexed_grouping_and_release");
    }
    const uint32_t groups = *std::max_element(components.begin(), components.end()) + 1;
    const auto backbone = balanced_backbone(components, groups, o.selection_seed);
    if (backbone.size() != groups) throw std::runtime_error("Expected one representative per Sketch group");
    std::vector<std::vector<uint32_t>> members(groups);
    for (uint32_t i = 0; i < n; ++i) members[components[i]].push_back(i);
    std::vector<uint32_t> representative(groups);
    for (auto i : backbone) representative[components[i]] = i;
    std::vector<char> chosen(n, 0);
    for (auto i : backbone) chosen[i] = 1;
    // The alignment may cover every assembly (manifest order) or only the
    // representatives (ascending manifest order): members never need markers.
    std::unique_ptr<AlignmentEvidence> evidence_rows;
    bool evidence_for_representatives = false;
    if (!o.evidence.empty()) {
        std::vector<std::string> representative_labels;
        for (auto i : backbone) representative_labels.push_back(data.labels[i]);
        const auto names = AlignmentEvidence::header_labels(o.evidence.string());
        evidence_for_representatives = names == representative_labels && names != data.labels;
        evidence_rows = std::make_unique<AlignmentEvidence>(AlignmentEvidence::read(
            o.evidence.string(), evidence_for_representatives ? representative_labels : data.labels, o.evidence_type == "protein"));
    }
    if (!backbone_only) {
        // Written through a rename so a concurrent reader never sees a partial file.
        const auto temporary = o.output / "components.tsv.tmp";
        std::ofstream file(temporary);
        file << "index\ttaxon\tcomponent\tbackbone\n";
        for (uint32_t i = 0; i < n; ++i)
            file << i << '\t' << data.labels[i] << '\t' << components[i] << '\t' << int(chosen[i]) << '\n';
        file.close();
        if (!file) throw std::runtime_error("Cannot write Sketch groups");
        fs::rename(temporary, o.output / "components.tsv");
    }
    std::vector<uint32_t> multi;
    for (uint32_t g = 0; g < groups; ++g) if (members[g].size() > 1) multi.push_back(g);
    std::stable_sort(multi.begin(), multi.end(), [&](uint32_t a, uint32_t b) { return members[a].size() > members[b].size(); });
    std::vector<BackboneTree> subtree(multi.size());
    std::vector<std::array<size_t, 3>> refinement(multi.size(), {0, 0, 0});  // core, variable and used columns
    std::map<uint32_t, size_t> subtree_of;
    for (size_t k = 0; k < multi.size(); ++k) subtree_of[multi[k]] = k;
    if (!backbone_only) {
        if (flanks && !multi.empty()) {
            store->build_flanks(components, o.threshold, o.threads, true);
            record("flank_sketch");
        }
        fs::create_directories(o.output / "groups");
        constexpr size_t kLarge = 256;
        auto build = [&](size_t k, int workers) {
            const uint32_t g = multi[k];
            const auto& ids = members[g];
            const size_t m = ids.size();
            std::vector<std::string> names;
            for (auto i : ids) names.push_back(data.labels[i]);
            std::vector<double> lower(m * (m - 1) / 2);
            #pragma omp parallel for num_threads(workers) schedule(dynamic, 4) if (workers > 1)
            for (long a = 1; a < long(m); ++a)
                for (long b = 0; b < a; ++b) lower[size_t(a) * (a - 1) / 2 + b] = store->distance(ids[a], ids[b]);
            std::vector<double> outside;
            if (groups > 1) {
                // Nearest other representative by BinDash distance roots the group.
                double best = std::numeric_limits<double>::infinity();
                uint32_t nearest = representative[g];
                for (uint32_t h = 0; h < groups; ++h) if (h != g) {
                    const double d = store->distance(representative[g], representative[h]);
                    if (d < best) { best = d; nearest = representative[h]; }
                }
                for (auto i : ids) outside.push_back(store->distance(nearest, i));
            }
            const fs::path stem = o.output / "groups" / ("g" + std::to_string(g));
            GroupDnj run_dnj = [&](const std::vector<std::string>& labels, const std::vector<double>& matrix) {
                {
                    std::ofstream out(stem.string() + ".phy");
                    out << labels.size() << '\n' << std::setprecision(17);
                    for (size_t a = 0; a < labels.size(); ++a) {
                        out << labels[a];
                        for (size_t b = 0; b < a; ++b) out << '\t' << matrix[a * (a - 1) / 2 + b];
                        out << '\n';
                    }
                    if (!out) throw std::runtime_error("Cannot write group matrix");
                }
                dnj(o, stem.string() + ".phy", stem.string() + ".nwk", stem.string() + ".log", workers > 1 ? o.threads : 1);
                auto tree = BackboneTree::read(stem.string() + ".nwk");
                check_leaves(tree, labels);
                for (const char* ext : {".phy", ".nwk", ".log"}) fs::remove(stem.string() + ext);
                return tree;
            };
            subtree[k] = group_tree(names, lower, outside, run_dnj);
            if (o.group_alignments && m >= 4 && store->core_row(ids[0]) && !store->core_row(ids[0])->empty()) {
                std::vector<const std::vector<uint64_t>*> rows;
                for (auto i : ids) rows.push_back(store->core_row(i));
                const auto alignment = variable_columns(rows, std::max<size_t>(2000, 24000000 / m), workers);
                refinement[k] = {alignment.columns, alignment.variable, alignment.rows[0].size()};
                std::ofstream out(stem.string() + ".fna");
                for (size_t a = 0; a < m; ++a) out << '>' << names[a] << '\n' << alignment.rows[a] << '\n';
                out.close();
                if (!out) throw std::runtime_error("Cannot write group alignment");
                if (!outside.empty()) {
                    std::ofstream distances(stem.string() + ".outside");
                    distances << std::setprecision(17);
                    for (size_t a = 0; a < m; ++a) distances << names[a] << '\t' << outside[a] << '\n';
                    distances.close();
                    if (!distances) throw std::runtime_error("Cannot write outside distances");
                }
            }
        };
        std::vector<std::exception_ptr> errors(multi.size());
        size_t large = 0;
        while (large < multi.size() && members[multi[large]].size() > kLarge) ++large;
        for (size_t k = 0; k < large; ++k) build(k, o.threads);
        #pragma omp parallel for num_threads(o.threads) schedule(dynamic, 1)
        for (long k = long(large); k < long(multi.size()); ++k) {
            try { build(size_t(k), 1); } catch (...) { errors[size_t(k)] = std::current_exception(); }
        }
        for (const auto& error : errors) if (error) std::rethrow_exception(error);
        record("group_subtrees");
        if (o.group_alignments) {
            std::ofstream table(o.output / "group_refine.tsv");
            table << "group\trepresentative\tmembers\tcore_columns\tvariable_columns\tused_columns\n";
            for (size_t k = 0; k < multi.size(); ++k)
                if (refinement[k][2])
                    table << multi[k] << '\t' << data.labels[representative[multi[k]]] << '\t' << members[multi[k]].size() << '\t'
                          << refinement[k][0] << '\t' << refinement[k][1] << '\t' << refinement[k][2] << '\n';
            table.close();
            if (!table) throw std::runtime_error("Cannot write group refinement table");
        }
        std::ofstream file(o.output / "group_trees.tsv");
        file << "representative\tsize\tnewick\n";
        for (size_t k = 0; k < multi.size(); ++k)
            file << data.labels[representative[multi[k]]] << '\t' << members[multi[k]].size() << '\t' << subtree[k].newick() << '\n';
        file.close();
        if (!file) throw std::runtime_error("Cannot write group trees");
    }
    BackboneTree tree;
    bool complete = false;
    if (groups == 1) {
        tree = subtree.at(0);  // one Sketch group: its subtree is the whole tree
        complete = true;
    } else if (!groups_only) {
        std::vector<std::string> names;
        for (auto i : backbone) names.push_back(data.labels[i]);
        const auto matrix = o.output / "distances.phy";
        if (evidence_rows && evidence_for_representatives) {
            std::vector<uint32_t> rows(backbone.size());
            std::iota(rows.begin(), rows.end(), 0u);
            evidence_rows->matrix(matrix.string(), rows, names, o.threads);
        } else if (evidence_rows) evidence_rows->matrix(matrix.string(), backbone, data.labels, o.threads);
        else if (store) store->matrix(matrix.string(), backbone, o.threads);
        else throw std::runtime_error("The backbone stage needs --evidence-alignment");
        record("backbone_distances_and_phylip");
        dnj(o, matrix, o.output / "backbone.nwk");
        record("dnj");
        tree = BackboneTree::read((o.output / "backbone.nwk").string());
        check_leaves(tree, names);
        if (!backbone_only) {
            for (size_t k = 0; k < multi.size(); ++k)
                graft(tree, tree.tips.at(data.labels[representative[multi[k]]]), subtree[k]);
            complete = true;
        }
    }
    if (complete) {
        const auto pending = o.output / "tree.pending.nwk";
        tree.write(pending.string());
        check_leaves(BackboneTree::read(pending.string()), data.labels);
        fs::rename(pending, o.output / "tree.nwk");
    }
    const auto evidence_stats = store ? store->flank_stats() : std::map<std::string, uint64_t>{};
    store.reset();
    record("validation_and_output");
    size_t largest = 0;
    for (auto g : multi) largest = std::max(largest, members[g].size());
    std::ofstream report(o.output / "summary.json");
    report << std::setprecision(12) << "{\n  \"state\":\"complete\",\"sketch_method\":\"BinDash\","
           << "\"stage\":\"" << o.stage << "\",\"group_resolution\":\"" << o.group_resolution << "\","
           << "\"distance_model\":\"" << (flanks ? "flanks-core" : "mash") << "\",\"selection\":\"one_per_group\","
           << "\"threads\":" << o.threads << ",\"k\":" << o.k << ",\"bins\":" << o.bins << ",\"hash_seed\":" << o.hash_seed
           << ",\"selection_seed\":" << o.selection_seed << ",\"threshold\":" << o.threshold
           << ",\"validated_leaves\":" << n << ",\"backbone\":" << backbone.size() << ",\"sketch_groups\":" << groups
           << ",\"groups_with_subtrees\":" << multi.size() << ",\"largest_group\":" << largest
           << ",\"tree_distances\":\"" << (evidence_rows ? o.evidence_type + "_alignment_p_distance" : std::string("sketch")) << "\""
           << ",\"complete_tree\":" << (complete ? "true" : "false") << ",\"pipeline_seconds\":"
           << std::chrono::duration<double>(Clock::now() - start).count() << ",\n  \"phases_seconds\":{";
    bool first = true;
    for (auto& p : phases) { report << (first ? "" : ",") << '"' << p.first << "\":" << p.second; first = false; }
    report << "}";
    if (flanks && !evidence_stats.empty()) {
        report << ",\n  \"flank_evidence\":{";
        first = true;
        for (auto& item : evidence_stats) { report << (first ? "" : ",") << '"' << item.first << "\":" << item.second; first = false; }
        report << "}";
    }
    report << "\n}\n";
    report.close();
    if (!report) throw std::runtime_error("Cannot write run summary");
}

int main(int argc, char** argv) {
    rabbit_tree::settle_allocator();
    try {
        const auto o = options(argc, argv);
        if (o.group_resolution != "none") run_hierarchical(o); else run(o);
        return 0;
    }
    catch (const std::exception& error) { std::cerr << "RabbitTree: " << error.what() << '\n'; return 1; }
}
