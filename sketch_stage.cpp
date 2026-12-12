#include "sketch_stage.h"

#include "alignment_evidence.h"
#include "backbone_selection.h"
#include "group_trees.h"
#include "phylip_rows.h"
#include "placement.h"
#include "process.h"
#include "sketch_store.h"

#include <array>
#include <cctype>
#include <chrono>
#include <filesystem>
#include <numeric>
#include <unordered_map>
#include <unordered_set>

namespace fs = std::filesystem;

namespace rabbit_tree {
namespace {

using Clock = std::chrono::steady_clock;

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

bool label_character(unsigned char c) {
    return std::isalnum(c) || c == '_' || c == '-' || c == '.';
}

// Derive labels from the user-visible file name, before resolving symlinks.
std::string assembly_name(fs::path file, bool require_fasta_suffix) {
    file = file.filename();
    auto suffix = [&] {
        std::string ext = file.extension().string();
        for (char& c : ext) c = char(std::tolower(static_cast<unsigned char>(c)));
        return ext;
    };
    if (suffix() == ".gz") file = file.stem();
    const auto ext = suffix();
    if (ext == ".fa" || ext == ".fna" || ext == ".fasta" || ext == ".fas" || ext == ".fsa")
        file = file.stem();
    else if (require_fasta_suffix) return {};
    std::string name = file.string();
    for (char& c : name) if (!label_character(c)) c = '_';
    return name;
}

void dnj(const std::string& program, const fs::path& matrix, const fs::path& tree, const fs::path& log,
         size_t leaves, int workers) {
    // CCPhylo synchronizes its team at every merge, even when the dynamic
    // search inspects only a few rows. Give a worker at least 2K input rows
    // and respect the caller's share of the team during concurrent stages.
    const int threads = int(std::min<size_t>(workers, std::max<size_t>(1, leaves / 2048)));
    Command command;
    command.arguments = {program, "tree", "-m", "dnj", "-t", std::to_string(threads), "-i", matrix.string(), "-o", tree.string()};
    command.output = log.string();
    try { run_command(command); }
    catch (const std::exception& error) {
        throw std::runtime_error(std::string("DNJ failed: ") + error.what() + ". Check the CCPhylo executable (--dnj).");
    }
    fs::remove(log);
}

void check_leaves(const BackboneTree& tree, const std::vector<std::string>& labels) {
    if (tree.tips.size() != labels.size()) throw std::runtime_error("Unexpected tree leaf count");
    for (const auto& name : labels) if (!tree.tips.count(name))
        throw std::runtime_error("Missing tree leaf: " + name);
}

// Seconds between successive calls, by name.
struct Phases {
    Clock::time_point start = Clock::now(), previous = start;
    std::map<std::string, double> seconds;
    void record(const std::string& name) {
        const auto now = Clock::now();
        seconds[name] = std::chrono::duration<double>(now - previous).count();
        previous = now;
    }
    void resume() { previous = Clock::now(); }
    void write(std::ostream& report) const {
        report << ",\n  \"phases_seconds\":{";
        bool first = true;
        for (auto& p : seconds) { report << (first ? "" : ",") << '"' << p.first << "\":" << p.second; first = false; }
        report << "}";
    }
};

}  // namespace

Samples read_samples(const std::string& path, SampleInput kind) {
    const fs::path source(path);
    Samples data;
    std::unordered_map<std::string, size_t> names;
    std::unordered_set<std::string> files;
    auto add = [&](const fs::path& file, std::string name) {
        if (!fs::is_regular_file(file)) throw std::runtime_error("Missing FASTA file: " + file.string());
        auto resolved = fs::canonical(file).string();
        if (resolved.find_first_of("\t\r\n") != std::string::npos)
            throw std::runtime_error("Cannot write a tab or newline in a FASTA path: " + resolved);
        if (kind == SampleInput::manifest) {
            if (name.empty() || !std::all_of(name.begin(), name.end(), label_character) || !names.emplace(name, 1).second)
                throw std::runtime_error("Invalid or duplicate sample label: " + name);
        } else {
            if (!files.insert(resolved).second) throw std::runtime_error("Repeated FASTA file: " + resolved);
            const auto inserted = names.emplace(name, 1);
            if (!inserted.second) {
                const std::string base = name;
                auto& count = inserted.first->second;
                do { name = base + "_" + std::to_string(++count); } while (!names.emplace(name, 1).second);
            }
        }
        data.labels.push_back(std::move(name));
        data.paths.push_back(std::move(resolved));
    };
    if (fs::is_directory(source)) {
        if (kind != SampleInput::list_or_directory)
            throw std::invalid_argument("For a FASTA directory use -i DIR without -l or --manifest");
        std::vector<fs::path> entries;
        for (const auto& item : fs::directory_iterator(source))
            if (!assembly_name(item.path(), true).empty() && item.is_regular_file()) entries.push_back(item.path());
        std::sort(entries.begin(), entries.end());
        for (const auto& file : entries) add(file, assembly_name(file, true));
    } else {
        std::ifstream input(source);
        if (!input) throw std::runtime_error("Cannot read input: " + path);
        std::string line;
        if (kind == SampleInput::manifest) {
            if (!std::getline(input, line)) throw std::runtime_error("Empty manifest: " + path);
            const auto header = fields(line);
            auto column = [&](const std::string& key) -> size_t {
                auto it = std::find(header.begin(), header.end(), key);
                if (it == header.end()) throw std::runtime_error("Missing manifest column: " + key);
                return size_t(it - header.begin());
            };
            const size_t name_col = column("taxon"), path_col = column("path");
            while (std::getline(input, line)) {
                if (line.empty() || line == "\r") continue;
                auto row = fields(line);
                if (std::max(name_col, path_col) >= row.size()) throw std::runtime_error("Truncated manifest row");
                if (row[path_col].empty()) throw std::runtime_error("Missing FASTA path for " + row[name_col]);
                add(source.parent_path() / row[path_col], row[name_col]);
            }
        } else {
            if (input.peek() == 0x1f || input.peek() == '>')
                throw std::invalid_argument("Use -i with a directory or a plain path list. Each FASTA file is one assembly.");
            while (std::getline(input, line)) {
                const auto start = line.find_first_not_of(" \t\r");
                if (start == std::string::npos || line[start] == '#') continue;
                const auto file = line.substr(start, line.find_last_not_of(" \t\r") - start + 1);
                if (file.find('\t') != std::string::npos)
                    throw std::invalid_argument("Expected one FASTA path per line. For a taxon/path table use --manifest.");
                add(source.parent_path() / file, assembly_name(file, false));
            }
        }
        if (!input.eof() || input.bad()) throw std::runtime_error("Error reading input: " + path);
    }
    if (data.labels.size() < 4 || data.labels.size() > INT_MAX)
        throw std::runtime_error("Expected at least four assemblies, found " + std::to_string(data.labels.size()));
    return data;
}

struct SketchStage::State {
    Samples data;
    SketchSettings o;
    fs::path output;
    Phases phases;
    std::unique_ptr<SketchStore> store;
    Grouping grouping;
    std::vector<std::vector<uint32_t>> members;
    std::vector<uint32_t> nearest;
    std::vector<uint32_t> representative;   // of every group
    std::vector<uint32_t> multi;            // groups with several members, largest first
    std::vector<BackboneTree> subtree;      // of multi
    bool grouped = false;

    void summary(const fs::path& directory, const char* stage, const char* distances, bool complete) const {
        std::ofstream report(directory / "summary.json");
        report << std::setprecision(12) << "{\n  \"state\":\"complete\",\"sketch_method\":\"BinDash\","
               << "\"stage\":\"" << stage << "\",\"group_resolution\":\"flanks-core\","
               << "\"distance_model\":\"flanks-core\",\"selection\":\"one_per_group\","
               << "\"threads\":" << o.threads << ",\"k\":" << o.k << ",\"bins\":" << o.bins << ",\"hash_seed\":" << o.hash_seed
               << ",\"selection_seed\":" << o.selection_seed << ",\"threshold\":" << o.threshold
               << ",\"validated_leaves\":" << data.labels.size() << ",\"backbone\":" << grouping.representatives.size()
               << ",\"sketch_groups\":" << grouping.groups
               << ",\"groups_with_subtrees\":" << multi.size() << ",\"largest_group\":" << grouping.largest_group
               << ",\"tree_distances\":\"" << distances << "\""
               << ",\"complete_tree\":" << (complete ? "true" : "false") << ",\"pipeline_seconds\":"
               << std::chrono::duration<double>(Clock::now() - phases.start).count();
        phases.write(report);
        report << "\n}\n";
        report.close();
        if (!report) throw std::runtime_error("Cannot write run summary");
    }

    void write_tree(const BackboneTree& tree, const fs::path& directory) const {
        const auto pending = directory / "tree.pending.nwk";
        tree.write(pending.string());
        check_leaves(BackboneTree::read(pending.string()), data.labels);
        fs::rename(pending, directory / "tree.nwk");
    }
};

SketchStage::SketchStage(const Samples& samples, const SketchSettings& settings, const std::string& output) : state_(new State) {
    const auto& o = settings;
    if (o.dnj.empty() || o.threads < 1 || o.k < 1 || o.k > 32 || o.bins < 64 || o.bins % 64 ||
        !std::isfinite(o.threshold) || o.threshold < 0 || o.threshold > 1)
        throw std::invalid_argument("Invalid Sketch settings");
    if (samples.labels.size() < 4 || samples.labels.size() != samples.paths.size()) throw std::invalid_argument("At least four assemblies required");
    state_->data = samples; state_->o = settings; state_->output = output;
    if (!fs::create_directories(state_->output)) throw std::runtime_error("Output directory already exists");
}

SketchStage::~SketchStage() = default;

const Grouping& SketchStage::partition() {
    State& s = *state_;
    if (s.grouping.groups) throw std::logic_error("The Sketch groups were already built");
    const auto& o = s.o;
    const auto& data = s.data;
    const uint32_t n = uint32_t(data.labels.size());
    s.phases.record("input_validation");
    s.store = std::make_unique<SketchStore>(o.bins, o.k, o.hash_seed);
    auto& store = s.store;
    store->build(data.paths, data.labels, o.threads);
    s.phases.record("sketch_and_index");
    auto& components = s.grouping.component;
    components = store->components(o.threshold, o.threads);
    const uint32_t groups = *std::max_element(components.begin(), components.end()) + 1;
    const auto backbone = balanced_backbone(components, groups, o.selection_seed);
    if (backbone.size() != groups) throw std::runtime_error("Expected one representative per Sketch group");
    auto& members = s.members;
    members.assign(groups, {});
    for (uint32_t i = 0; i < n; ++i) members[components[i]].push_back(i);
    auto& representative = s.representative;
    representative.assign(groups, 0);
    for (auto i : backbone) representative[components[i]] = i;
    std::vector<char> chosen(n, 0);
    for (auto i : backbone) chosen[i] = 1;
    {
        // Written through a rename so a concurrent reader never sees a partial file.
        const auto temporary = s.output / "components.tsv.tmp";
        std::ofstream file(temporary);
        file << "index\ttaxon\tcomponent\tbackbone\n";
        for (uint32_t i = 0; i < n; ++i)
            file << i << '\t' << data.labels[i] << '\t' << components[i] << '\t' << int(chosen[i]) << '\n';
        file.close();
        if (!file) throw std::runtime_error("Cannot write Sketch groups");
        fs::rename(temporary, s.output / "components.tsv");
    }
    auto& multi = s.multi;
    for (uint32_t g = 0; g < groups; ++g) if (members[g].size() > 1) multi.push_back(g);
    std::stable_sort(multi.begin(), multi.end(), [&](uint32_t a, uint32_t b) { return members[a].size() > members[b].size(); });
    s.grouping.groups = groups;
    s.grouping.representatives = backbone;
    s.grouping.groups_with_subtrees = multi.size();
    for (auto g : multi) s.grouping.largest_group = std::max(s.grouping.largest_group, members[g].size());

    std::vector<uint32_t> needs_outgroup;
    for (auto group : multi) if (members[group].size() > 2) needs_outgroup.push_back(group);
    s.nearest = store->nearest_outgroups(representative, needs_outgroup, o.threads);
    store->release_index(o.threads);
    s.phases.record("indexed_grouping_and_release");
    return s.grouping;
}

void SketchStage::build_subtrees(bool keep, int threads) {
    State& s = *state_;
    if (!s.grouping.groups || s.grouped) throw std::logic_error("Expected an unused Sketch partition");
    s.phases.resume();
    const auto& o = s.o;
    const auto& data = s.data;
    auto& store = s.store;
    const auto& multi = s.multi;
    const auto& members = s.members;
    const auto& components = s.grouping.component;
    const auto& representative = s.representative;
    const auto& nearest = s.nearest;
    const uint32_t groups = s.grouping.groups;
    auto& subtree = s.subtree;
    subtree.resize(multi.size());
    if (!multi.empty()) {
        store->build_flanks(components, o.threshold, threads);
        s.phases.record("flank_sketch");
    }
    fs::create_directories(s.output / "groups");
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
        if (m > 2 && groups > 1) {
            // Larger subtrees use an outgroup for rooting. A pair is rooted at its midpoint.
            for (auto i : ids) outside.push_back(store->distance(nearest[g], i));
        }
        const fs::path stem = s.output / "groups" / ("g" + std::to_string(g));
        GroupDnj run_dnj = [&](const std::vector<std::string>& labels, const std::vector<double>& matrix) {
            write_lower_phylip(stem.string() + ".phy", labels.size(),
                               [&](size_t i) -> const std::string& { return labels[i]; },
                               [&](size_t i, size_t j) { return matrix[i * (i - 1) / 2 + j]; }, workers);
            dnj(o.dnj, stem.string() + ".phy", stem.string() + ".nwk", stem.string() + ".log", labels.size(), workers);
            auto tree = BackboneTree::read(stem.string() + ".nwk");
            check_leaves(tree, labels);
            for (const char* ext : {".phy", ".nwk"}) fs::remove(stem.string() + ext);
            return tree;
        };
        subtree[k] = group_tree(names, lower, outside, run_dnj);
    };
    std::vector<std::exception_ptr> errors(multi.size());
    size_t large = 0;
    while (large < multi.size() && members[multi[large]].size() > kLarge) ++large;
    for (size_t k = 0; k < large; ++k) build(k, threads);
    #pragma omp parallel for num_threads(threads) schedule(dynamic, 1)
    for (long k = long(large); k < long(multi.size()); ++k) {
        try { build(size_t(k), 1); } catch (...) { errors[size_t(k)] = std::current_exception(); }
    }
    for (const auto& error : errors) if (error) std::rethrow_exception(error);
    fs::remove(s.output / "groups");
    s.phases.record("group_subtrees");
    {
        std::ofstream file(s.output / "group_trees.tsv");
        file << "representative\tsize\tnewick\n";
        for (size_t k = 0; k < multi.size(); ++k)
            file << data.labels[representative[multi[k]]] << '\t' << members[multi[k]].size() << '\t' << subtree[k].newick() << '\n';
        file.close();
        if (!file) throw std::runtime_error("Cannot write group trees");
    }
    // One Sketch group: its subtree is the whole tree.
    if (groups == 1) s.write_tree(subtree.at(0), s.output);
    if (!keep || groups == 1) {
        store.reset();
        if (groups != 1) { subtree.clear(); subtree.shrink_to_fit(); }
    }
    s.phases.record("validation_and_output");
    s.summary(s.output, "groups", "sketch", groups == 1);
    s.grouped = true;
}

std::string SketchStage::tree(const std::string& directory) {
    State& s = *state_;
    if (!s.grouped) throw std::logic_error("The Sketch groups come first");
    if (s.grouping.groups == 1) return (s.output / "tree.nwk").string();
    if (!s.store) throw std::logic_error("The sketches were not kept");
    const fs::path out(directory);
    fs::create_directories(out);
    s.phases.resume();
    std::vector<std::string> names;
    for (auto i : s.grouping.representatives) names.push_back(s.data.labels[i]);
    const auto matrix = out / "distances.phy";
    s.store->matrix(matrix.string(), s.grouping.representatives, s.o.threads);
    s.phases.record("backbone_distances_and_phylip");
    dnj(s.o.dnj, matrix, out / "backbone.nwk", out / "dnj.log", names.size(), s.o.threads);
    s.phases.record("dnj");
    auto tree = BackboneTree::read((out / "backbone.nwk").string());
    check_leaves(tree, names);
    for (size_t k = 0; k < s.multi.size(); ++k)
        graft(tree, tree.tips.at(s.data.labels[s.representative[s.multi[k]]]), s.subtree[k]);
    s.write_tree(tree, out);
    s.store.reset();
    s.phases.record("tree_validation_and_output");
    s.summary(out, "all", "sketch", true);
    return (out / "tree.nwk").string();
}

std::string evidence_backbone(const std::vector<std::string>& taxa, const std::string& alignment,
                              const std::string& program, const std::string& directory, int threads) {
    const auto start = Clock::now();
    const fs::path out(directory);
    if (!fs::create_directories(out)) throw std::runtime_error("Output directory already exists");
    const auto evidence = AlignmentEvidence::read(alignment, taxa);
    std::vector<uint32_t> rows(taxa.size());
    std::iota(rows.begin(), rows.end(), 0u);
    const auto matrix = out / "distances.phy";
    evidence.matrix(matrix.string(), rows, taxa, threads);
    const double distances = std::chrono::duration<double>(Clock::now() - start).count();
    dnj(program, matrix, out / "backbone.nwk", out / "dnj.log", taxa.size(), threads);
    check_leaves(BackboneTree::read((out / "backbone.nwk").string()), taxa);
    const double total = std::chrono::duration<double>(Clock::now() - start).count();
    std::ofstream report(out / "summary.json");
    report << std::setprecision(12) << "{\n  \"state\":\"complete\",\"stage\":\"backbone\",\"threads\":" << threads
           << ",\"backbone\":" << taxa.size() << ",\"columns\":" << evidence.columns()
           << ",\"tree_distances\":\"" << "protein_alignment_p_distance\""
           << ",\"pipeline_seconds\":" << total
           << ",\n  \"phases_seconds\":{\"backbone_distances_and_phylip\":" << distances << ",\"dnj\":" << total - distances << "}\n}\n";
    report.close();
    if (!report) throw std::runtime_error("Cannot write run summary");
    return (out / "backbone.nwk").string();
}

}  // namespace rabbit_tree
