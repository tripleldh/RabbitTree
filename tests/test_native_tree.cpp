#include "alignment_evidence.h"
#include "backbone_selection.h"
#include "flank_sketch.h"
#include "group_trees.h"
#include "numa_locality.h"
#include "placement.h"
#include "sketch_stage.h"
#include "sketch_store.h"

#include <filesystem>
#include <random>
#include <set>

using namespace rabbit_tree;

static void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

static void check_worker_places() {
    using namespace rabbit_numa;
    const std::vector<Node> nodes{{2, {1, 4, 7, 12}}, {5, {18}}, {9, {27, 33, 52}}};
    const auto places = workerPlaces(5, nodes);
    require(places.size() == 5, "Missing worker CPU set");
    std::vector<int> cpus;
    for (size_t i = 0; i < places.size(); ++i) {
        const auto& node = nodes[workerNode(i, places.size(), nodes)];
        const auto& place = places[i];
        require(place.id == node.id && !place.cpus.empty(), "Worker assigned to the wrong NUMA node");
        cpus.insert(cpus.end(), place.cpus.begin(), place.cpus.end());
    }
    require(cpus == std::vector<int>({1, 4, 7, 12, 18, 27, 33, 52}), "CPU sets overlap or omit allowed CPUs");
    require(workerPlaces(9, nodes).empty(), "Oversubscribed team must use default scheduling");
    require(workerPlaces(2, {nodes[0]}).empty(), "Single node must use default scheduling");
    require(workerPlaces(2, {}).empty(), "No NUMA topology must use default scheduling");
}

static void check_inputs(const std::string& scratch_dir) {
    namespace fs = std::filesystem;
    const auto base = fs::path(scratch_dir), dir = base / "assemblies";
    fs::create_directories(dir / "nested");
    for (auto file : {"a.FNA", "b.fa", "c strain.fasta", "d.fna.gz", "x.faa", "nested/extra.fa"})
        std::ofstream(dir / file) << ">one\nACGTA\n>two\nACGTA\n";
    const auto list = (base / "genomes.list").string();
    std::ofstream(list) << "# Example\r\nassemblies/d.fna.gz\r\n\nassemblies/a.FNA\nassemblies/b.fa\nassemblies/c strain.fasta\n";
    const auto files = read_samples(list, SampleInput::list);
    const auto sorted = read_samples(dir.string(), SampleInput::list_or_directory);
    require(files.labels == std::vector<std::string>({"d","a","b","c_strain"}), "List order or labels changed");
    require(sorted.labels == std::vector<std::string>({"a","b","c_strain","d"}), "Directory selection or order changed");
    require(files.paths[0] == sorted.paths[3] && files.paths == read_samples(list, SampleInput::list_or_directory).paths,
            "Relative list paths must resolve from the list directory");
    const auto manifest = (base / "taxa.tsv").string();
    std::ofstream(manifest) << "path\ttaxon\nassemblies/a.FNA\tone\nassemblies/b.fa\ttwo\n"
                               "assemblies/c strain.fasta\tthree\nassemblies/d.fna.gz\tfour\n";
    const auto named = read_samples(manifest);
    require(named.paths == sorted.paths && named.labels[2] == "three", "Explicit manifest lost its names or paths");
    std::ofstream(dir / "a.fa") << ">x\nACGTA\n";
    require(read_samples(dir.string(), SampleInput::list_or_directory).labels[1] == "a_2", "Ambiguous leaf names");
    for (const auto* bad : {"assemblies/a.FNA\n", "missing.fna\n"}) {
        std::ofstream(list, std::ios::app) << bad;
        bool rejected = false;
        try { read_samples(list, SampleInput::list); } catch (const std::runtime_error&) { rejected = true; }
        require(rejected, "Accepted a repeated or missing FASTA file");
        fs::resize_file(list, fs::file_size(list) - std::string(bad).size());
    }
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

static void check_core_key_index() {
    using Wide = unsigned __int128;
    const Wide space = Wide(1) << 64;
    std::mt19937_64 random(43085);
    std::vector<uint64_t> candidates{
        0, 3, (UINT64_C(1) << 61) + 5, (UINT64_C(1) << 63) + 17, UINT64_MAX - 1};
    // More than eight candidates in one bin take the binary-search path.
    for (uint64_t i = 0; i < 40; ++i) candidates.push_back((UINT64_C(1) << 62) + 7 * i * i + 11);
    std::sort(candidates.begin(), candidates.end());
    for (uint32_t bins : {1U, 3U, 8U, 1024U, 65536U}) {
        detail::FlankKeyIndex index;
        index.reset(candidates, bins);
        require(index.size() == candidates.size(), "Core index lost candidates");
        // Independent interval oracle: the first integer in bin b is
        // ceil(b * 2^64 / bins). Do not reuse the implementation's multiply-
        // high bin calculation, including for non-power-of-two budgets.
        std::vector<uint64_t> starts(bins), probes{0, 1, UINT64_MAX - 1, UINT64_MAX};
        for (uint32_t bin = 0; bin < bins; ++bin) {
            const Wide first = (space * bin + bins - 1) / bins;
            const Wide end = (space * (bin + 1) + bins - 1) / bins;
            starts[bin] = uint64_t(first);
            if (bins <= 1024) { probes.push_back(uint64_t(first)); probes.push_back(uint64_t(end - 1)); }
        }
        for (auto key : candidates) {
            probes.push_back(key);
            if (key) probes.push_back(key - 1);
            if (key != UINT64_MAX) probes.push_back(key + 1);
        }
        for (unsigned i = 0; i < 1000; ++i) probes.push_back(random());
        uint64_t previous_key = 0; FlankSketch::Slot previous{0, 0}; bool first_probe = true;
        std::sort(probes.begin(), probes.end());
        for (auto key : probes) {
            const size_t bin = size_t(std::upper_bound(starts.begin(), starts.end(), key) - starts.begin() - 1);
            const auto slot = FlankSketch::slot(key, bins);
            require(slot.bin == bin, "Hash range bin differs from interval oracle");
            if (!first_probe && previous.bin == slot.bin && previous_key <= key)
                require(previous.rank <= slot.rank, "Position inside a bin must not decrease with the key");
            previous = slot; previous_key = key; first_probe = false;
            const auto expected = std::lower_bound(candidates.begin(), candidates.end(), key);
            const size_t position = expected != candidates.end() && *expected == key
                ? size_t(expected - candidates.begin()) : detail::FlankKeyIndex::npos;
            require(index.find(key) == position, "Core index lookup differs from sorted-search oracle");
        }
        index.reset({UINT64_MAX}, bins);
        require(index.find(UINT64_MAX) == 0 && index.find(UINT64_MAX - 1) == detail::FlankKeyIndex::npos,
                "Numeric hash maximum mishandled at last-bin boundary");
        index.reset({}, bins);
        require(index.find(0) == detail::FlankKeyIndex::npos && index.find(UINT64_MAX) == detail::FlankKeyIndex::npos,
                "Empty index must find nothing");
        index.reset({0}, bins);
        require(index.find(0) == 0 && index.find(1) == detail::FlankKeyIndex::npos, "Zero is a valid candidate hash");
    }
    bool rejected = false;
    try { detail::FlankKeyIndex index; index.reset({5, 5}, 4); } catch (const std::invalid_argument&) { rejected = true; }
    require(rejected, "Core index accepted repeated candidates");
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
        CoreFlanks packed;
        packed.build(selected_sources, selected_inputs, selected_groups, arm, seed, budget, minimum, threads, false, true);
        require(actual.groups() == usable && actual.windows() == windows, "Core intersection/group counts differ");
        for (size_t a = 0; a < order.size(); ++a) for (size_t b = a; b < order.size(); ++b) {
            if (selected_groups[a] != selected_groups[b]) continue; // Store guards cross-component use.
            const auto before = actual.compare(a, b), after = packed.compare(a, b);
            require(before.shared == after.shared && before.differences == after.differences,
                    "Variable-base packing changed core distance counts");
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

    // A usable, entirely constant core has a nonzero denominator even though
    // its packed row has no words. The minimum-evidence fallback must not fire.
    {
        const size_t copies = 12;
        std::vector<SketchInfo> same(copies, inputs[3]);
        std::vector<FlankSketch> shared(copies, sources[3]);
        std::vector<uint32_t> group(copies, 0);
        CoreFlanks dense, packed;
        dense.build(shared, same, group, arm, seed, 64, 1, 2);
        packed.build(shared, same, group, arm, seed, 64, 1, 2, false, true);
        const auto count = packed.compare(0, copies-1);
        require(!dense.row(0).empty() && packed.row(0).empty() &&
                count.shared == dense.row(0).size() && count.differences == 0,
                "Packing a constant core lost its denominator");
    }

    // Compare the per-bin bound on genuine minima with a scan of their
    // complete union, including repeated keys and groups without a core.
    for (uint32_t bins : {3U, 19U, 64U}) {
        std::vector<FlankSketch> minima(sample_count), fallback;
        for (size_t i = 0; i < records.size(); ++i) {
            minima[i].reset(bins);
            std::vector<uint8_t> repeated(bins);
            for (const auto& seq : records[i])
                minima[i].add_contig(seq.data(), seq.size(), arm, seed, repeated);
            minima[i].finish(repeated);
        }
        CoreFlanks exhaustive, bounded;
        exhaustive.build(minima, inputs, groups, arm, seed, bins, 1, 1);
        bounded.build(fallback, inputs, groups, arm, seed, bins, 1, 4, true);
        require(exhaustive.groups() == bounded.groups() && exhaustive.windows() == bounded.windows(),
                "Per-bin minima bound changed the number of core windows");
        for (size_t i = 0; i < records.size(); ++i) {
            require(exhaustive.row(i) == bounded.row(i), "Per-bin minima bound changed a core row");
            if (bounded.row(i).empty() && groups[i] != 72)
                require(fallback[i].keys == minima[i].keys && fallback[i].middles == minima[i].middles,
                        "Per-bin minima bound changed the fallback sketch");
        }
    }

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

// Compare the in-place posting ranks with equality of the packed 16-bit
// values. Feed the builder out of order, with repeated signatures, mixed
// case, ambiguous bases, contig breaks and both bin addressing paths.
static void check_posting_ranks() {
    constexpr uint32_t n = 17;
    std::mt19937 random(8404);
    for (uint32_t groups : {2u, 3u}) for (int k : {1, 19, 32}) {
        const uint32_t bins = groups * 64;
        rabbit_bindash::Builder builder(n, bins, k, 73);
        Sketch::BinDash current(groups, k, 16, 73);
        std::vector<Sketch::BinDash> reference(n, current);
        for (uint32_t turn = 0; turn < n; ++turn) {
            const uint32_t id = turn * 7 % n;
            for (size_t len : {size_t(8), size_t(350), size_t(70)}) {
                std::string seq(len, 'a');
                if (id % 4) for (char& c : seq) c = "ACGTacgt"[random() % 8];
                seq[len/2] = 'N';
                current.update(seq.data(), seq.size());
                for (size_t start = 0; start + k <= len; ++start)
                    if (seq.substr(start, k).find('N') == std::string::npos)
                        reference[id].update(seq.data() + start, k);
            }
            require(current.getRawNonempty() == reference[id].getRawNonempty(), "BinDash occupancy changed");
            reference[id].finalize();
            builder.finishSketch(current, id);
        }
        auto prepared = builder.finish(3);
        for (uint32_t id = 0; id < n; ++id) {
            const auto& packed = reference[id].packedSignatures();
            require(std::equal(packed.begin(), packed.end(), prepared->data.signatures(id)), "BinDash rolling hash changed");
            const auto* ranks = prepared->data.postingRanks(id);
            for (uint32_t bin = 0; bin < bins; ++bin) {
                const auto list = prepared->index.binView(bin).posting(ranks[bin]);
                size_t pos = 0;
                for (uint32_t j = 0; j < n; ++j)
                    if (reference[id].getBinValue(bin) == reference[j].getBinValue(bin)) {
                        require(pos < list.size && list.data[pos] == j, "Wrong posting member or order");
                        ++pos;
                    }
                require(pos == list.size, "Spurious BinDash posting");
            }
        }
    }
}

static void check_outgroups(const std::string& dir) {
    constexpr uint32_t bins = 64;
    std::mt19937 random(8403);
    std::vector<std::string> paths, labels;
    for (int i = 0; i < 48; ++i) {
        std::string seq(320, 'A');
        for (char& base : seq) base = "ACGT"[random() % 4];
        const std::string name = "rep" + std::to_string(i);
        labels.push_back(name);
        // Several IDs have the same signature. Both scans must break ties
        // according to representative order, including all-zero match counts.
        paths.push_back(i % 5 == 1 ? paths.back() : dir + "/" + name + ".fa");
        if (i % 5 != 1) std::ofstream(paths.back()) << '>' << name << '\n' << seq << '\n';
    }
    SketchStore store(bins, 19, 42);
    store.build(paths, labels, 2);
    std::vector<uint32_t> reps(paths.size());
    std::iota(reps.begin(), reps.end(), 0);
    std::shuffle(reps.begin(), reps.end(), random);
    auto check_order = [&](size_t count) {
        std::vector<uint32_t> selected(reps.begin(), reps.begin()+count), queries(count);
        std::iota(queries.begin(), queries.end(), 0);
        const auto actual = store.nearest_outgroups(selected, queries, 2);
        for (uint32_t g : queries) {
            uint32_t expected = UINT32_MAX;
            double best = std::numeric_limits<double>::infinity();
            for (uint32_t h : queries) if (h != g) {
                const double d = store.distance(selected[g], selected[h]);
                if (d < best) { best = d; expected = selected[h]; }
            }
            require(actual[g] == expected, "Indexed outgroup differs from exhaustive BinDash distances");
        }
    };
    check_order(8);
    check_order(40);
    // Compare the production grouping with a direct graph traversal. The
    // first manifest member of each component determines its label.
    for (double cutoff : {0., 0.05, 0.15, 1.}) {
        std::vector<uint32_t> expected(paths.size(), UINT32_MAX);
        uint32_t count = 0;
        for (uint32_t root = 0; root < paths.size(); ++root) {
            if (expected[root] != UINT32_MAX) continue;
            expected[root] = count++;
            std::vector<uint32_t> queue{root};
            for (size_t k = 0; k < queue.size(); ++k)
                for (uint32_t j = 0; j < paths.size(); ++j)
                    if (expected[j] == UINT32_MAX && store.distance(queue[k], j) <= cutoff) {
                        expected[j] = expected[root];
                        queue.push_back(j);
                    }
        }
        require(store.components(cutoff, 2) == expected, "Indexed grouping differs from direct distances");
    }
    const auto before = store.distance(reps[1], reps[2]);
    store.release_index(2);
    require(store.distance(reps[1], reps[2]) == before, "Index release changed a packed signature");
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
}

static void check_alignment_evidence(const std::string& scratch_dir) {
    const std::string path = scratch_dir + "/evidence.faa";
    // 70 columns cross the 64-column block boundary of the distance kernel.
    std::string a(70, 'A'), b(70, 'A'), c(70, '-');
    b[0] = 'R'; b[65] = 'W'; b[10] = '-'; b[11] = 'X';   // two mismatches, two unobserved columns
    a[20] = 'a';                                          // lower case is the same residue
    { std::ofstream out(path); out << ">x\n" << a.substr(0, 30) << "\n" << a.substr(30) << "\n>y\n" << b << "\n>z\n" << c << "\n"; }
    const std::vector<std::string> labels{"x", "y", "z"};
    const auto evidence = AlignmentEvidence::read(path, labels);
    require(evidence.size() == 3 && evidence.columns() == 70, "Evidence alignment dimensions differ");
    require(std::abs(evidence.distance(0, 1) - 2.0 / 68.0) < 1e-15 && evidence.distance(1, 0) == evidence.distance(0, 1),
            "Evidence p-distance must count mismatches over jointly observed columns");
    require(evidence.distance(0, 0) == 0 && evidence.distance(0, 2) == 1, "Identical rows are 0; rows sharing nothing are 1");
    bool rejected = false;
    try { AlignmentEvidence::read(path, {"y", "x", "z"}); } catch (const std::runtime_error&) { rejected = true; }
    require(rejected, "Evidence rows must follow the manifest order");
    const std::string matrix = scratch_dir + "/evidence.phy";
    evidence.matrix(matrix, {0, 1}, labels, 2);
    std::ifstream in(matrix); std::string line; std::getline(in, line);
    require(line == "2", "Evidence matrix header differs");
    std::getline(in, line); require(line == "x", "First PHYLIP row has no distances");
    std::getline(in, line); require(line.rfind("y\t0.0294117647", 0) == 0, "Evidence matrix value differs");
}

// Path length between two leaves of a (rooted or rerooted) BackboneTree.
static double leaf_distance(const BackboneTree& t, const std::string& a, const std::string& b) {
    auto climb = [&](int node) {
        std::vector<std::pair<int, double>> path;
        double total = 0;
        for (; node >= 0; node = t.nodes[node].parent) { path.push_back({node, total}); total += t.nodes[node].length; }
        return path;
    };
    const auto pa = climb(t.tips.at(a)), pb = climb(t.tips.at(b));
    for (const auto& x : pa) for (const auto& y : pb) if (x.first == y.first) return x.second + y.second;
    throw std::runtime_error("Leaves are not connected");
}

static void check_group_trees(const std::string& scratch_dir) {
    const auto path = scratch_dir + "/group.nwk";
    // Rooted binary tree: rerooting must suppress the old degree-two root.
    std::ofstream(path) << "((A:1,B:2):2,(C:1,D:3):4);\n";
    const auto base = BackboneTree::read(path);
    const std::vector<std::string> names{"A", "B", "C", "D"};
    for (const auto& which : {std::make_pair("A", 0.5), std::make_pair("D", 3.0), std::make_pair("C", 0.0)}) {
        const auto moved = rerooted(base, base.tips.at(which.first), which.second);
        require(moved.tips.size() == 4, "Rerooting lost a leaf");
        for (size_t i = 0; i < 4; ++i)
            for (size_t j = 0; j < i; ++j)
                require(std::abs(leaf_distance(moved, names[i], names[j]) - leaf_distance(base, names[i], names[j])) < 1e-12,
                        "Rerooting changed a leaf-to-leaf distance");
        const auto& root = moved.nodes[0];
        require(root.children.size() == 2, "The new root must sit on one edge");
        size_t internal = 0;
        for (const auto& node : moved.nodes)
            if (node.parent >= 0 && !node.children.empty()) {
                ++internal;
                require(node.children.size() == 2, "A degree-two node survived rerooting");
            }
        require(internal == 2, "A four-leaf binary tree has two internal nodes besides the root");
    }
    const auto at_a = rerooted(base, base.tips.at("A"), 0.25);
    bool tip_below_root = false;
    for (int c : at_a.nodes[0].children)
        if (at_a.nodes[c].name == "A") tip_below_root = std::abs(at_a.nodes[c].length - 0.25) < 1e-12;
    require(tip_below_root, "The root must sit `distal` above the child");

    std::ofstream(path) << "((X:1,Y:2):1,Z:3);\n";
    auto host = BackboneTree::read(path);
    std::ofstream(path) << "((a:1,b:1):1,c:2);\n";
    graft(host, host.tips.at("Y"), BackboneTree::read(path));
    std::ofstream(path) << host.newick() << "\n";
    const auto grown = BackboneTree::read(path);
    require(grown.tips.size() == 5 && !grown.tips.count("Y"), "Grafting must replace the representative leaf");
    require(std::abs(leaf_distance(grown, "X", "a") - 5) < 1e-12 && std::abs(leaf_distance(grown, "c", "Z") - 8) < 1e-12 &&
            std::abs(leaf_distance(grown, "a", "b") - 2) < 1e-12, "Grafted distances differ");

    // Group of three, outside lineage attached 0.5 above C: the group is rooted on C's edge.
    std::ofstream(path) << "(A:1,B:1,C:2);\n";
    const GroupDnj fixed = [&](const std::vector<std::string>&, const std::vector<double>&) { return BackboneTree::read(path); };
    const std::vector<std::string> trio{"A", "B", "C"};
    const auto rooted = group_tree(trio, {2, 3, 3}, {2.7, 2.7, 0.7}, fixed);
    require(std::abs(leaf_distance(rooted, "A", "C") - 3) < 1e-9 && std::abs(leaf_distance(rooted, "A", "B") - 2) < 1e-9,
            "Group tree distances differ");
    bool tip = false;
    for (int c : rooted.nodes[0].children)
        if (rooted.nodes[c].name == "C") tip = std::abs(rooted.nodes[c].length - 0.5) < 1e-9;
    require(tip, "Least-squares rooting must follow the nearest outside lineage");
    const auto unrooted = group_tree(trio, {2, 3, 3}, {}, fixed);
    require(unrooted.nodes[0].children.size() == 3, "Without an outside lineage the DNJ tree is kept");
    const auto cherry = group_tree({"P", "Q"}, {0.4}, {0.1, 0.2}, fixed);
    require(cherry.tips.size() == 2 && std::abs(leaf_distance(cherry, "P", "Q") - 0.4) < 1e-12 &&
            std::abs(cherry.nodes[cherry.tips.at("P")].length - 0.2) < 1e-12, "Two members form a cherry");
}

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    check_worker_places();
    check_inputs(argv[1]);
    check_group_trees(argv[1]);
    check_alignment_evidence(argv[1]);
    check_windows();
    check_window_visitor();
    check_core_key_index();
    check_core_flanks(argv[1]);
    check_posting_ranks();
    check_outgroups(argv[1]);
    check_selection();
    check_placement(argv[1]);
}
