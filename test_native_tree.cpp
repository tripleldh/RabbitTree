#include "backbone_selection.h"
#include "flank_sketch.h"
#include "placement.h"
#include "sketch_store.h"

#include <random>
#include <set>

using namespace rabbit_tree;

static void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

static std::string reverse_complement(std::string seq) {
    std::reverse(seq.begin(), seq.end());
    const std::string alphabet = "ACGT", complement = "TGCA";
    for (char& c : seq) {
        auto index = alphabet.find(c);
        if (index != std::string::npos) c = complement[index];
    }
    return seq;
}

static uint64_t pack(const std::string& sequence) {
    uint64_t key = 0;
    for (char c : sequence) key = (key << 2) | std::string("ACGT").find(c);
    return key;
}

static void check_windows() {
    std::mt19937 rng(123);
    std::string a(7100, 'A'), b(5400, 'C');
    for (auto* seq : {&a, &b}) for (char& c : *seq) c = "ACGT"[rng() % 4];
    a[105] = 'N';
    std::vector<std::string> contigs{a, b, b.substr(300, 600), a.substr(0, 16)};
    for (unsigned arm : {1U, 10U, 16U}) {
        FlankSketch native, reverse;
        constexpr unsigned bins = 1024, seed = 91;
        native.reset(bins);
        reverse.reset(bins);
        std::vector<uint8_t> duplicates(bins), reverse_duplicates(bins);
        std::vector<uint64_t> keys(bins, UINT64_MAX), middles(bins), copies(bins);
        for (const std::string& seq : contigs) {
            native.add_contig(seq.data(), seq.size(), arm, seed, duplicates);
            const auto rc = reverse_complement(seq);
            reverse.add_contig(rc.data(), rc.size(), arm, seed, reverse_duplicates);
            const unsigned width = 32 + 2 * arm;
            for (size_t i = 0; i + width <= seq.size(); ++i) {
                const auto window = seq.substr(i, width);
                if (window.find('N') != std::string::npos) continue;
                const auto flank = window.substr(0, arm) + window.substr(width - arm);
                const auto minus = reverse_complement(flank);
                if (flank == minus) continue;
                const uint64_t key = FlankSketch::hash(pack(std::min(flank, minus)), seed);
                const unsigned bin = key >> 54;
                if (key == UINT64_MAX || key > keys[bin]) continue;
                if (key == keys[bin]) { ++copies[bin]; continue; }
                keys[bin] = key;
                copies[bin] = 1;
                const auto middle = window.substr(arm, 32);
                middles[bin] = pack(flank < minus ? middle : reverse_complement(middle));
            }
        }
        native.finish(duplicates);
        reverse.finish(reverse_duplicates);
        for (size_t i = 0; i < bins; ++i) {
            if (copies[i] > 1) keys[i] = UINT64_MAX;
            require(native.keys[i] == keys[i] && reverse.keys[i] == keys[i], "Flank, strand or copy-count mismatch");
            if (keys[i] != UINT64_MAX) require(native.middles[i] == middles[i] && reverse.middles[i] == middles[i],
                                                "Payload orientation or coordinates mismatch");
        }
        require(native.compare(reverse).differences == 0, "Reverse complement distance is nonzero");
    }
    FlankSketch x, y;
    x.keys = y.keys = {12, 28, UINT64_MAX};
    x.middles = {0, 0, 0};
    y.middles = {UINT64_MAX, 3, UINT64_MAX};
    auto counts = x.compare(y);
    require(counts.shared == 2 && counts.differences == 33, "Count differing bases once per two bits");
}

// Deliberately enumerate substrings, never call visit_windows/add_contig when
// constructing expected loci. The oracle retains original record boundaries
// and all occurrences, even if the two occurrences have different payloads.
using OracleLoci = std::map<uint64_t, std::vector<std::string>>;
static OracleLoci oracle_loci(const std::vector<std::string>& contigs,
                             unsigned arm, uint64_t seed) {
    OracleLoci result;
    const size_t width = 2 * arm + 32;
    for (auto sequence : contigs) {
        for (char& base : sequence) base = char(std::toupper(static_cast<unsigned char>(base)));
        for (size_t start = 0; start + width <= sequence.size(); ++start) {
            const auto window = sequence.substr(start, width);
            if (window.find_first_not_of("ACGT") != std::string::npos) continue;
            const auto sides = window.substr(0, arm) + window.substr(width - arm);
            const auto opposite = reverse_complement(sides);
            if (sides == opposite) continue;
            const auto key = FlankSketch::hash(pack(std::min(sides, opposite)), seed);
            if (key == UINT64_MAX) continue;
            auto middle = window.substr(arm, 32);
            if (opposite < sides) middle = reverse_complement(middle);
            result[key].push_back(middle);
        }
    }
    return result;
}

static void check_window_visitor() {
    std::mt19937 random(27641);
    std::string sequence(377, 'A');
    for (char& base : sequence) base = "ACGT"[random() % 4];
    sequence[0] = 'N'; sequence[96] = 'n'; sequence[172] = '-';
    for (size_t i = 200; i < 250; ++i) sequence[i] = char(std::tolower(sequence[i]));
    for (unsigned arm : {1U, 10U, 16U}) {
        const size_t width = 2 * arm + 32;
        // Include exactly one window, a too-short contig, ambiguous bases,
        // rolling windows, and a flank palindrome whose orientation is unknown.
        const std::vector<std::string> contigs{
            sequence, sequence.substr(201, width), sequence.substr(201, width - 1),
            std::string(arm, 'A') + std::string(32, 'C') + std::string(arm, 'T')};
        const auto expected = oracle_loci(contigs, arm, 42);
        OracleLoci observed;
        for (const auto& contig : contigs)
            FlankSketch::visit_windows(contig.data(), contig.size(), arm, 42,
                [&](uint64_t key, uint64_t middle) {
                    std::string unpacked(32, 'A');
                    for (int j = 31; j >= 0; --j) { unpacked[j] = "ACGT"[middle & 3]; middle >>= 2; }
                    observed[key].push_back(unpacked);
                });
        require(observed == expected, "Raw window visitor differs from coordinate oracle");
    }
}

static void check_core_key_upper_bounds() {
    using Wide = unsigned __int128;
    const Wide space = Wide(1) << 64;
    std::mt19937_64 random(43085);
    const std::vector<uint64_t> candidates{
        0, 3, (UINT64_C(1) << 61) + 5, (UINT64_C(1) << 63) + 17, UINT64_MAX - 1};
    for (uint32_t bins : {1U, 3U, 8U, 1024U}) {
        detail::FlankKeyUpperBounds filter;
        filter.reset(candidates, bins);
        // Independent interval oracle: the first integer in bin b is
        // ceil(b * 2^64 / bins). Do not reuse the implementation's multiply-
        // high bin calculation, including for non-power-of-two budgets.
        std::vector<uint64_t> starts(bins), upper(bins, 0), probes{0, 1, UINT64_MAX - 1, UINT64_MAX};
        for (uint32_t bin = 0; bin < bins; ++bin) {
            const Wide first = (space * bin + bins - 1) / bins;
            const Wide end = (space * (bin + 1) + bins - 1) / bins;
            starts[bin] = uint64_t(first);
            probes.push_back(uint64_t(first));
            probes.push_back(uint64_t(end - 1));
            for (auto key : candidates)
                if (Wide(key) >= first && Wide(key) < end) upper[bin] = std::max(upper[bin], key);
        }
        for (auto key : candidates) {
            probes.push_back(key);
            probes.push_back(key); // Every repeat of an accepted locus must survive.
            if (key) probes.push_back(key - 1);
            if (key != UINT64_MAX) probes.push_back(key + 1);
            require(filter.allows(key), "Upper-bound filter rejected an indexed key");
        }
        for (unsigned i = 0; i < 1000; ++i) probes.push_back(random());
        const std::set<uint64_t> exact(candidates.begin(), candidates.end());
        std::map<uint64_t, size_t> unfiltered_counts, filtered_counts;
        for (auto key : probes) {
            const size_t bin = size_t(std::upper_bound(starts.begin(), starts.end(), key) - starts.begin() - 1);
            require(filter.allows(key) == (key <= upper[bin]), "Hash range upper bound differs from interval oracle");
            if (exact.count(key)) ++unfiltered_counts[key];
            if (filter.allows(key) && exact.count(key)) ++filtered_counts[key];
        }
        require(unfiltered_counts == filtered_counts, "Upper-bound filter changed exact occurrence counts");
        require(!filter.allows(UINT64_MAX), "Hash maximum above retained keys should be rejected");
        filter.reset({UINT64_MAX}, bins);
        require(filter.allows(UINT64_MAX), "Numeric hash maximum mishandled at last-bin boundary");
        filter.reset({}, bins);
        require(filter.allows(0) && !filter.allows(1) && !filter.allows(UINT64_MAX),
                "Empty bins must have zero upper bounds, with exact lookup resolving key zero");
        filter.reset({0}, bins);
        require(filter.allows(0) && !filter.allows(1), "Zero is a valid candidate hash");
    }
}

static void check_core_flanks(const std::string& scratch_dir) {
    constexpr unsigned arm = 10, seed = 19, sample_count = 73;
    std::mt19937 random(674235);
    std::vector<std::string> loci(11, std::string(52, 'A'));
    for (auto& locus : loci) for (char& base : locus) base = "ACGT"[random() % 4];
    // Reusing one arm does not make a *pair* of flanks ambiguous.
    loci[8].replace(0, arm, loci[0].substr(0, arm));
    loci[9].replace(52 - arm, arm, loci[0].substr(52 - arm));
    loci[10] = std::string(arm, 'A') + std::string(32, 'C') + std::string(arm, 'T');
    std::vector<std::vector<std::string>> records(sample_count);
    std::vector<OracleLoci> original(sample_count);
    std::vector<SketchInfo> inputs(sample_count);
    std::vector<FlankSketch> sources(sample_count);
    std::vector<uint32_t> groups(sample_count, 0);
    groups[70] = groups[71] = 70;
    groups[72] = 72;
    for (unsigned sample = 0; sample < sample_count; ++sample) {
        for (unsigned locus = 0; locus < loci.size(); ++locus) {
            if (sample >= 70 && locus != 0) continue;
            if (sample == 33 && locus == 4) continue; // Lost in the second batch.
            auto sequence = loci[locus];
            const unsigned position = arm + sample % 32;
            sequence[position] = "ACGT"[(std::string("ACGT").find(sequence[position]) + sample % 4) % 4];
            if ((sample + locus) % 2) sequence = reverse_complement(sequence);
            if (sample == 1 && locus == 6) {
                records[sample].push_back(sequence.substr(0, 25));
                records[sample].push_back(sequence.substr(25)); // Never bridge records.
            } else {
                if (sample == 2 && locus == 7) sequence[26] = 'N';
                records[sample].push_back(sequence);
            }
            if (sample == 66 && locus == 5) {
                sequence = reverse_complement(sequence);
                sequence[arm] = sequence[arm] == 'A' ? 'C' : 'A';
                records[sample].push_back(sequence); // Ambiguous even with a different payload.
            }
        }
        if (sample % 2) std::reverse(records[sample].begin(), records[sample].end());
        inputs[sample].fileName = scratch_dir + "/core_" + std::to_string(sample) + ".fa";
        std::ofstream fasta(inputs[sample].fileName);
        for (size_t contig = 0; contig < records[sample].size(); ++contig) {
            fasta << ">c" << contig << '\n' << records[sample][contig] << '\n';
            inputs[sample].totalSeqLength += records[sample][contig].size();
        }
        original[sample] = oracle_loci(records[sample], arm, seed);
        for (const auto& locus : original[sample])
            if (locus.second.size() == 1) sources[sample].keys.push_back(locus.first);
    }
    // Recovery must use the whole component's candidate union, not just its
    // first member's winning keys. Source middles are intentionally absent.
    sources[0].keys.clear();

    auto verify = [&](const std::vector<uint32_t>& order, uint32_t budget, uint32_t minimum, int threads) {
        std::vector<SketchInfo> selected_inputs;
        std::vector<FlankSketch> selected_sources;
        std::vector<uint32_t> selected_groups;
        for (auto sample : order) {
            selected_inputs.push_back(inputs[sample]);
            selected_sources.push_back(sources[sample]);
            selected_groups.push_back(groups[sample]);
        }
        std::map<uint32_t, std::vector<size_t>> members;
        for (size_t i = 0; i < order.size(); ++i) members[selected_groups[i]].push_back(i);
        std::map<uint32_t, std::vector<uint64_t>> retained;
        uint64_t usable = 0, windows = 0;
        for (const auto& group : members) {
            if (group.second.size() < 2) continue;
            std::set<uint64_t> candidates;
            for (auto i : group.second)
                candidates.insert(selected_sources[i].keys.begin(), selected_sources[i].keys.end());
            for (auto key : candidates) {
                bool unique_everywhere = true;
                for (auto i : group.second) {
                    const auto at = original[order[i]].find(key);
                    if (at == original[order[i]].end() || at->second.size() != 1) unique_everywhere = false;
                }
                if (unique_everywhere) retained[group.first].push_back(key);
            }
            auto& keys = retained[group.first];
            if (keys.size() < minimum) keys.clear();
            else {
                keys.resize(std::min<size_t>(keys.size(), budget));
                ++usable; windows += keys.size();
            }
        }
        if (budget == 64 && minimum == 1)
            require(retained[0].size() == 6 && retained[70].size() == 1,
                    "Core fixture must contain six unique shared loci and one separate-group locus");
        CoreFlanks actual;
        actual.build(selected_sources, selected_inputs, selected_groups, arm, seed, budget, minimum, threads);
        require(actual.groups() == usable && actual.windows() == windows, "Core intersection/group counts differ");
        for (size_t a = 0; a < order.size(); ++a) for (size_t b = a; b < order.size(); ++b) {
            if (selected_groups[a] != selected_groups[b]) continue; // Store guards cross-component use.
            const auto& keys = retained[selected_groups[a]];
            uint64_t different = 0;
            for (auto key : keys) {
                const auto& left = original[order[a]].at(key).front();
                const auto& right = original[order[b]].at(key).front();
                for (size_t base = 0; base < 32; ++base) different += left[base] != right[base];
            }
            const auto observed = actual.compare(a, b);
            require(observed.shared == keys.size() && observed.differences == different,
                    "Core payload, orientation, unique locus or batch intersection differs");
        }
        // A fresh grouping can make every former core member a singleton.
        // Reusing the public object must clear both row payloads and statistics.
        std::vector<uint32_t> singleton_groups(order.size());
        std::iota(singleton_groups.begin(), singleton_groups.end(), 0);
        actual.build(selected_sources, selected_inputs, singleton_groups, arm, seed, budget, minimum, threads);
        require(actual.groups() == 0 && actual.windows() == 0, "Core rebuild retained old statistics");
        for (size_t i = 0; i < order.size(); ++i)
            require(actual.compare(i, i).shared == 0, "Core rebuild retained old locus payloads");
        actual.build(selected_sources, selected_inputs, selected_groups, arm, seed, budget, minimum, threads);
        require(actual.groups() == usable && actual.windows() == windows, "Core repeated build accumulated statistics");
        for (size_t i = 0; i < order.size(); ++i)
            require(actual.compare(i, i).shared == retained[selected_groups[i]].size(),
                    "Core rebuild did not restore the expected locus rows");
    };
    std::vector<uint32_t> order(sample_count);
    std::iota(order.begin(), order.end(), 0);
    verify(order, 64, 1, 1);
    verify(order, 4, 3, 2);
    verify(order, 64, 10, 2); // Insufficient shared core must remain unavailable.
    std::shuffle(order.begin(), order.end(), random);
    verify(order, 64, 1, 4);
    verify(order, 4, 3, 4);

    // The record-length audit must fail before accepting stale FASTA inputs,
    // including a mismatch in a member reached after the first batch.
    for (unsigned bad_member : {0U, 40U, 66U}) {
        auto changed = inputs;
        ++changed[bad_member].totalSeqLength;
        bool rejected = false;
        try {
            CoreFlanks invalid;
            invalid.build(sources, changed, groups, arm, seed, 64, 1, 2);
        } catch (const std::runtime_error& error) {
            rejected = std::string(error.what()).find("Invalid or changed core-locus input") != std::string::npos;
        }
        require(rejected, "Core FASTA length change went undetected");
    }
}

static void check_selection() {
    std::vector<uint32_t> groups{0,0,1,2,0,3,2,2,3,1,2,4,4,5,3,4,6,0,7,6,4,1,7,2,8,9,10,10,1,9};
    const std::map<uint64_t, std::vector<uint32_t>> expected{
        {0, {0,2,4,8,10,11,13,16,18,21,22,24,25,26}},
        {42, {0,5,7,9,13,14,16,19,20,21,22,24,26,29}},
        {20261202, {0,5,6,9,11,13,14,18,19,21,23,24,27,29}},
        {4294967329ULL, {5,7,8,9,13,15,16,17,18,19,22,24,25,26}},
        {UINT64_MAX, {1,2,6,8,9,11,13,16,18,19,23,24,27,29}}};
    for (const auto& entry : expected)
        require(balanced_backbone(groups, 14, entry.first) == entry.second, "Seeded balanced selection changed");
}

static void check_placement(const std::string& scratch_dir) {
    const auto path = scratch_dir + "/backbone.nwk";
    std::ofstream(path) << "((A:1,B:2):2,C:1,D:3);\n";
    auto tree = BackboneTree::read(path);
    const int a = tree.tips.at("A"), b = tree.tips.at("B"), c = tree.tips.at("C"), d = tree.tips.at("D");
    PlacementScratch work;
    auto interior = work.fit(tree, {a,b,c,d}, {2.1,3.1,2.7,4.7});
    require(interior.child == tree.nodes[a].parent && std::abs(interior.distal - .7) < 1e-12 &&
            std::abs(interior.pendant - .4) < 1e-12, "Incorrect internal-edge placement");
    auto at_tip = work.fit(tree, {a,b,c,d}, {0,3,4,6});
    require(at_tip.child == a && at_tip.distal == 0 && at_tip.pendant == 0, "Zero-distance placement");
    tree.attach({interior, interior, at_tip}, {"X","Y","Z"});
    tree.write(path);
    auto full = BackboneTree::read(path);
    require(full.tips.size() == 7 && full.nodes[full.tips.at("X")].parent == full.nodes[full.tips.at("Y")].parent,
            "Lost query or resolved an exact attachment tie");
    require(full.nodes[full.tips.at("A")].parent == full.nodes[full.tips.at("Z")].parent,
            "Lost the backbone leaf at a zero-distance placement");
}

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    check_windows();
    check_window_visitor();
    check_core_key_upper_bounds();
    check_core_flanks(argv[1]);
    check_selection();
    check_placement(argv[1]);
}
