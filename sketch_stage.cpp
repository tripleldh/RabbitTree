#include "sketch_stage.h"

#include "alignment_evidence.h"
#include "backbone_selection.h"
#include "group_alignment.h"
#include "group_trees.h"
#include "placement.h"
#include "process.h"
#include "sketch_store.h"

#include <array>
#include <chrono>
#include <filesystem>
#include <numeric>
#include <set>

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

void dnj(const std::string& program, const fs::path& matrix, const fs::path& tree, const fs::path& log, int threads) {
    Command command;
    command.arguments = {program, "tree", "-m", "dnj", "-t", std::to_string(threads), "-i", matrix.string(), "-o", tree.string()};
    command.output = log.string();
    try { run_command(command); }
    catch (const std::exception& error) { throw std::runtime_error(std::string("DNJ failed: ") + error.what()); }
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

Samples read_samples(const std::string& manifest_path) {
    const fs::path manifest(manifest_path);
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

struct SketchStage::State {
    Samples data;
    SketchSettings o;
    fs::path output;
    Phases phases;
    std::unique_ptr<SketchStore> store;
    Grouping grouping;
    std::vector<std::vector<uint32_t>> members;
    std::vector<uint32_t> representative;   // of every group
    std::vector<uint32_t> multi;            // groups with several members, largest first
    std::vector<BackboneTree> subtree;      // of multi
    std::map<std::string, uint64_t> flank_evidence;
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
        if (!flank_evidence.empty()) {
            report << ",\n  \"flank_evidence\":{";
            bool first = true;
            for (auto& item : flank_evidence) { report << (first ? "" : ",") << '"' << item.first << "\":" << item.second; first = false; }
            report << "}";
        }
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

const Grouping& SketchStage::groups(const std::function<bool(const Grouping&)>& announce) {
    State& s = *state_;
    if (s.grouped) throw std::logic_error("The Sketch groups were already built");
    const auto& o = s.o;
    const auto& data = s.data;
    const uint32_t n = uint32_t(data.labels.size());
    s.phases.record("input_validation");
    s.store = std::make_unique<SketchStore>(o.bins, o.k, o.hash_seed);
    auto& store = s.store;
    store->build(data.paths, data.labels, o.threads, true);
    s.phases.record("sketch_and_index");
    auto& components = s.grouping.component;
    components = store->components(o.threshold, o.threads, "components", false);
    store->release_index(o.threads);
    s.phases.record("indexed_grouping_and_release");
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
    // The caller may start on the representatives now.
    const bool keep = announce ? announce(s.grouping) : false;

    auto& subtree = s.subtree;
    subtree.resize(multi.size());
    std::vector<std::array<size_t, 3>> refinement(multi.size(), {0, 0, 0});  // core, variable and used columns
    if (!multi.empty()) {
        store->build_flanks(components, o.threshold, o.threads, true);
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
            double best = std::numeric_limits<double>::infinity();
            uint32_t nearest = representative[g];
            for (uint32_t h = 0; h < groups; ++h) if (h != g) {
                const double d = store->distance(representative[g], representative[h]);
                if (d < best) { best = d; nearest = representative[h]; }
            }
            for (auto i : ids) outside.push_back(store->distance(nearest, i));
        }
        const fs::path stem = s.output / "groups" / ("g" + std::to_string(g));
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
            dnj(o.dnj, stem.string() + ".phy", stem.string() + ".nwk", stem.string() + ".log", workers > 1 ? o.threads : 1);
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
    s.phases.record("group_subtrees");
    if (o.group_alignments) {
        std::ofstream table(s.output / "group_refine.tsv");
        table << "group\trepresentative\tmembers\tcore_columns\tvariable_columns\tused_columns\n";
        for (size_t k = 0; k < multi.size(); ++k)
            if (refinement[k][2])
                table << multi[k] << '\t' << data.labels[representative[multi[k]]] << '\t' << members[multi[k]].size() << '\t'
                      << refinement[k][0] << '\t' << refinement[k][1] << '\t' << refinement[k][2] << '\n';
        table.close();
        if (!table) throw std::runtime_error("Cannot write group refinement table");
    }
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
    s.flank_evidence = store->flank_stats();
    if (!keep || groups == 1) {
        store.reset();
        if (groups != 1) { subtree.clear(); subtree.shrink_to_fit(); }
    }
    s.phases.record("validation_and_output");
    s.summary(s.output, "groups", "sketch", groups == 1);
    s.grouped = true;
    return s.grouping;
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
    dnj(s.o.dnj, matrix, out / "backbone.nwk", out / "dnj.log", s.o.threads);
    s.phases.record("dnj");
    auto tree = BackboneTree::read((out / "backbone.nwk").string());
    check_leaves(tree, names);
    for (size_t k = 0; k < s.multi.size(); ++k)
        graft(tree, tree.tips.at(s.data.labels[s.representative[s.multi[k]]]), s.subtree[k]);
    s.write_tree(tree, out);
    s.flank_evidence = s.store->flank_stats();
    s.store.reset();
    s.phases.record("tree_validation_and_output");
    s.summary(out, "all", "sketch", true);
    return (out / "tree.nwk").string();
}

std::string evidence_backbone(const std::vector<std::string>& taxa, const std::string& alignment, bool protein,
                              const std::string& program, const std::string& directory, int threads) {
    const auto start = Clock::now();
    const fs::path out(directory);
    if (!fs::create_directories(out)) throw std::runtime_error("Output directory already exists");
    const auto evidence = AlignmentEvidence::read(alignment, taxa, protein);
    std::vector<uint32_t> rows(taxa.size());
    std::iota(rows.begin(), rows.end(), 0u);
    const auto matrix = out / "distances.phy";
    evidence.matrix(matrix.string(), rows, taxa, threads);
    const double distances = std::chrono::duration<double>(Clock::now() - start).count();
    dnj(program, matrix, out / "backbone.nwk", out / "dnj.log", threads);
    check_leaves(BackboneTree::read((out / "backbone.nwk").string()), taxa);
    const double total = std::chrono::duration<double>(Clock::now() - start).count();
    std::ofstream report(out / "summary.json");
    report << std::setprecision(12) << "{\n  \"state\":\"complete\",\"stage\":\"backbone\",\"threads\":" << threads
           << ",\"backbone\":" << taxa.size() << ",\"columns\":" << evidence.columns()
           << ",\"tree_distances\":\"" << (protein ? "protein" : "dna") << "_alignment_p_distance\""
           << ",\"pipeline_seconds\":" << total
           << ",\n  \"phases_seconds\":{\"backbone_distances_and_phylip\":" << distances << ",\"dnj\":" << total - distances << "}\n}\n";
    report.close();
    if (!report) throw std::runtime_error("Cannot write run summary");
    return (out / "backbone.nwk").string();
}

}  // namespace rabbit_tree
