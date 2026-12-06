#include "backbone_selection.h"
#include "placement.h"
#include "sketch_store.h"

#include <charconv>
#include <cerrno>
#include <chrono>
#include <cstring>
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
    fs::path manifest, output;
    std::string dnj = "ccphylo", mode = "backbone", model = "mash";
    int threads = 1, k = 19;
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
                "  --distance-model mash|flanks|flanks-core  BinDash or nucleotide flank distances\n"
                "  --mode backbone|full-dnj      Balanced backbone and placement (default) or full DNJ\n"
                "  --backbone-size N             Backbone budget (default 2000)\n"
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
        else if (key == "--cluster-threshold") {
            size_t count = 0;
            o.threshold = std::stod(value, &count);
            if (count != value.size()) throw std::invalid_argument("Invalid threshold: " + value);
        } else throw std::invalid_argument("Unknown option: " + key);
    }
    if (o.manifest.empty() || o.output.empty() || o.dnj.empty() || o.threads < 1 || o.k < 1 || o.k > 32 ||
        o.bins < 64 || o.bins % 64 || o.budget < 4 || !std::isfinite(o.threshold) ||
        o.threshold < 0 || o.threshold > 1 ||
        (o.mode != "full-dnj" && o.mode != "backbone") ||
        (o.model != "mash" && o.model != "flanks" && o.model != "flanks-core"))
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

void dnj(const Options& o, const fs::path& matrix, const fs::path& tree) {
    std::vector<std::string> args{o.dnj, "tree", "-m", "dnj", "-t", std::to_string(o.threads),
                                  "-i", matrix.string(), "-o", tree.string()};
    std::vector<char*> argv;
    for (auto& s : args) argv.push_back(s.data());
    argv.push_back(nullptr);
    posix_spawn_file_actions_t actions;
    if (posix_spawn_file_actions_init(&actions)) throw std::runtime_error("Cannot prepare DNJ process");
    const auto log = o.output / "dnj.log";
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
    const bool flank_model = o.model == "flanks" || o.model == "flanks-core";
    const bool indexed = o.mode == "backbone" || flank_model;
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
    if (flank_model) {
        store->build_flanks(components, o.threshold, o.threads, o.model == "flanks-core");
        record("flank_sketch");
    }
    std::vector<uint32_t> backbone, all(n), queries;
    std::iota(all.begin(), all.end(), 0);
    if (o.mode == "full-dnj" || n <= o.budget) backbone = all;
    else backbone = balanced_backbone(components, o.budget, o.selection_seed);
    std::set_difference(all.begin(), all.end(), backbone.begin(), backbone.end(), std::back_inserter(queries));
    std::vector<std::string> backbone_names;
    for (auto i : backbone) backbone_names.push_back(data.labels[i]);
    record("balanced_selection");
    const auto matrix = o.output / "distances.phy", pending = o.output / "tree.pending.nwk";
    store->matrix(matrix.string(), backbone, o.threads);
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
                        distances[j] = store->distance(queries[i], backbone[j]);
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
    const auto evidence = store->flank_stats();
    store.reset();
    fs::rename(pending, o.output / "tree.nwk");
    record("validation_and_output");
    std::ofstream report(o.output / "summary.json");
    report << std::setprecision(12) << "{\n  \"state\":\"complete\",\"sketch_method\":\"BinDash\","
           << "\"distance_model\":\"" << o.model << "\",\"selection\":\"" << (o.mode == "backbone" ? "balanced" : "all") << "\","
           << "\"index_built\":" << (indexed ? "true" : "false") << ",\"threads\":" << o.threads
           << ",\"k\":" << o.k << ",\"bins\":" << o.bins << ",\"hash_seed\":" << o.hash_seed
           << ",\"selection_seed\":" << o.selection_seed << ",\"threshold\":" << o.threshold
           << ",\"validated_leaves\":" << n << ",\"backbone\":" << backbone.size()
           << ",\"placed\":" << queries.size() << ",\"pipeline_seconds\":"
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

int main(int argc, char** argv) {
    try { run(options(argc, argv)); return 0; }
    catch (const std::exception& error) { std::cerr << "RabbitTree: " << error.what() << '\n'; return 1; }
}
