// Checks of the marker route that do not need a genome or an external program:
// codon phase of the bundled library, translation, grafting, hit acceptance
// and the projection of a profile alignment back onto its columns.
#include "group_graft.h"
#include "marker_calls.h"
#include "marker_phase.h"
#include "marker_seed.h"

#include <array>
#include <fstream>
#include <iostream>
#include <string>

static int failures = 0;

static void expect(bool ok, const char* message) {
    if (!ok) { std::cerr << "FAIL " << message << '\n'; ++failures; }
}

template<class F> static void expect_throw(F&& call, const char* message) {
    bool threw = false;
    try { call(); } catch (const std::exception&) { threw = true; }
    expect(threw, message);
}

static rabbit_tree::marker::Hit hit(uint32_t gene, long start, long end, double coverage, double score) {
    rabbit_tree::marker::Hit h;
    h.gene = gene; h.contig = "c"; h.start = start; h.end = end; h.coverage = coverage; h.evalue = 1e-20; h.score = score;
    return h;
}

int main(int argc, char** argv) {
    if (argc < 3) return 2;
    const std::string dir = argv[1], library = argv[2];
    using rabbit_tree::marker::Hit;

    {
        const auto phases = rabbit_tree::marker::library_phases(library);
        size_t phase12 = 0;
        for (uint8_t p : phases.phase) phase12 += p == 1 || p == 2;
        expect(phases.markers.size() == 31, "the bundled library has 31 markers");
        expect(phase12 == 14220, "the bundled library has 14220 first and second codon columns");
    }
    {
        const std::string sequence = "ATGGCTTAA";
        for (const char* location : {"101..109", "complement(101..109)"}) {
            const std::string header = std::string("x [location=") + location + "] [gbkey=CDS]";
            const auto coordinates = rabbit_tree::marker::validate_cds(header, sequence);
            expect(coordinates.size() == 9, "a complete CDS keeps every base");
            const auto phase = rabbit_tree::marker::aligned_phases(sequence, sequence);
            expect(phase.size() == 9 && phase[0] == 1 && phase[1] == 2 && phase[2] == 3 && phase[8] == 3, "coding phase is 1,2,3 along the CDS");
        }
        expect(rabbit_tree::marker::cds_coordinates("complement(join(10..12,20..25))") == std::vector<long>({24, 23, 22, 21, 20, 19, 11, 10, 9}),
               "complement(join) walks the segments in coding order");
        const auto gapped = rabbit_tree::marker::aligned_phases("A-TG---GCT.", "ATGGCT");
        expect(gapped == std::vector<uint8_t>({1, 0, 2, 3, 0, 0, 0, 1, 2, 3, 0}), "gaps take no codon phase");
        expect_throw([&] { rabbit_tree::marker::validate_cds("x [location=<1..9] [gbkey=CDS]", "ATGGCTTAA"); }, "a partial location is rejected");
        expect_throw([&] { rabbit_tree::marker::validate_cds("x [location=1..9] [gbkey=CDS] [codon_start=2]", "ATGGCTTAA"); }, "codon_start other than 1 is rejected");
        expect_throw([&] { rabbit_tree::marker::validate_cds("x [location=1..9] [gbkey=CDS] [partial=true]", "ATGGCTTAA"); }, "partial=true is rejected");
        expect_throw([&] { rabbit_tree::marker::validate_cds("x [location=1..9] [gbkey=CDS]", "ATGGCTNAA"); }, "an ambiguous CDS is rejected");
        expect_throw([&] { rabbit_tree::marker::validate_cds("x [location=1..10] [gbkey=CDS]", "ATGGCTTAA"); }, "a location that disagrees with the sequence is rejected");
        expect_throw([&] { rabbit_tree::marker::aligned_phases("ACGT", "AGCT"); }, "a reference alignment may not change the CDS");
        expect_throw([&] { rabbit_tree::marker::cds_coordinates("join(1..6,4..9)"); }, "overlapping CDS segments are rejected");
        std::vector<std::array<uint32_t, 3>> votes;
        const auto agreed = rabbit_tree::marker::unanimous_phases({{1, 2, 3, 0, 1}, {1, 3, 3, 0, 0}, {0, 2, 3, 0, 0}}, &votes);
        expect(agreed == std::vector<uint8_t>({1, 0, 3, 0, 0}), "a column needs one agreed phase");
        expect(votes[1] == std::array<uint32_t, 3>({0, 2, 1}), "votes keep each phase");
        const std::string model = dir + "/model.hmm";
        std::ofstream(model) << "HMMER3/f\nLENG 3\nALPH DNA\nMAP yes\nHMM A C G T\n"
                                " 1 0 0 0 0 1 A - - -\n 2 0 0 0 0 5 T - - -\n 3 0 0 0 0 9 G - - -\n//\n";
        expect(rabbit_tree::marker::hmm_map(model) == std::vector<long>({0, 4, 8}), "the HMM map is the original alignment column");
        std::ofstream(model) << "HMMER3/f\nLENG 3\nALPH DNA\nMAP no\nHMM A C G T\n"
                                " 1 0 0 0 0 1 A - - -\n 2 0 0 0 0 5 T - - -\n 3 0 0 0 0 9 G - - -\n//\n";
        expect_throw([&] { rabbit_tree::marker::hmm_map(model); }, "a profile without MAP is rejected");
        std::vector<uint8_t> mask;
        const auto selected = rabbit_tree::marker::select_codon_columns({"ACGTAC", "a-gt-c"}, {1, 2, 3, 0, 2, 3}, mask);
        expect(selected.size() == 2 && selected[0] == "ACA" && selected[1] == "A--" && mask == std::vector<uint8_t>({1, 1, 0, 0, 1, 0}),
               "first and second codon positions are kept in order");
        expect_throw([&] { std::vector<uint8_t> unused; rabbit_tree::marker::select_codon_columns({"--G"}, {1, 2, 3}, unused); },
                     "a row with no selected base is rejected");
    }
    {
        const std::vector<uint8_t> mask = {0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0};
        std::vector<std::string> protein;
        const auto summary = rabbit_tree::marker::translate({"a", "b"}, {"CATGGCTTAAAAA", "-atggcntgg-aa"}, mask, protein);
        expect(protein.size() == 2 && protein[0] == "MA-K" && protein[1] == "M-W-" && summary.codons == 4,
               "stops, ambiguities and gaps become missing amino acids");
        expect_throw([&] { std::vector<std::string> unused; rabbit_tree::marker::translate({"a"}, {"ATG"}, {1, 1, 0, 1}, unused); },
                     "a mask of a different width is rejected");
    }
    {
        rabbit_tree::GroupTrees groups;
        groups.representatives = {"B"}; groups.newick["B"] = "((B:1,b1:1):2,b2:3)"; groups.size["B"] = 3;
        size_t grafted = 0;
        expect(rabbit_tree::graft_groups("(A:1,(B:0.5,C:2):1);\n", groups, &grafted) == "(A:1,(((B:1,b1:1):2,b2:3):0.5,C:2):1);\n" && grafted == 1,
               "a representative leaf is replaced and keeps its branch");
        groups.representatives = {"B", "C"};
        groups.newick["B"] = "(B:1,C:1)"; groups.size["B"] = 2;
        groups.newick["C"] = "(C:1,c1:1)"; groups.size["C"] = 2;
        expect(rabbit_tree::graft_groups("(A:1,B:1,C:1);", groups, &grafted) == "(A:1,(B:1,C:1):1,(C:1,c1:1):1);" && grafted == 2,
               "text inserted for one group is not scanned for another");
        groups.representatives = {"B"}; groups.newick = {{"B", "(B:1,x:1)"}}; groups.size = {{"B", 2}};
        expect(rabbit_tree::graft_groups("(AB:1,B:1,BB:2);", groups) == "(AB:1,(B:1,x:1):1,BB:2);",
               "a longer name that contains a representative is left as it is");
        rabbit_tree::GroupTrees missing;
        missing.newick["Z"] = "(Z:1,z:1)"; missing.size["Z"] = 2;
        expect_throw([&] { rabbit_tree::graft_groups("(A:1,B:1);", missing); }, "a representative that is not a leaf is an error");
        const std::string table = dir + "/groups.tsv";
        std::ofstream(table) << "representative\tsize\tnewick\nR\t2\t(R:1,s:1);\n";
        const auto read = rabbit_tree::read_group_trees(table);
        expect(read.newick.at("R") == "(R:1,s:1)" && read.size.at("R") == 2, "a group tree table is read without its terminator");
        std::ofstream(table) << "representative\tsize\tnewick\nR\t2\t(R:1,s:1)\n";
        expect_throw([&] { rabbit_tree::read_group_trees(table); }, "a group tree must end with a semicolon");
        std::ofstream(table) << "taxon\tsize\tnewick\n";
        expect_throw([&] { rabbit_tree::read_group_trees(table); }, "a group tree table has a fixed header");
    }
    {
        std::map<uint32_t, std::string> skipped;
        auto chosen = rabbit_tree::marker::partial_hits({hit(0, 10, 110, .6, 100)}, {}, &skipped);
        expect(chosen.size() == 1 && chosen[0].gene == 0 && skipped.empty(), "one partial segment of a marker is kept");
        chosen = rabbit_tree::marker::partial_hits({hit(0, 10, 110, .6, 100)}, {hit(0, 10, 110, .6, 100)}, &skipped);
        expect(chosen.empty(), "a marker already accepted is not called again");
        chosen = rabbit_tree::marker::partial_hits({hit(0, 10, 110, .9, 100)}, {}, &skipped);
        expect(chosen.empty() && skipped[0] == "not_a_coverage_only_rejection", "a long hit is not a partial call");
        chosen = rabbit_tree::marker::partial_hits({hit(0, 10, 110, .6, 100), hit(0, 200, 300, .6, 80)}, {}, &skipped);
        expect(chosen.empty() && skipped[0] == "multiple_segments_unresolved", "two segments of one marker are left unresolved");
        chosen = rabbit_tree::marker::partial_hits({hit(0, 10, 110, .6, 100)}, {hit(1, 10, 110, .9, 100)}, &skipped);
        expect(chosen.empty() && skipped[0] == "existing_marker_overlap", "a partial hit may not cover an accepted marker");
        chosen = rabbit_tree::marker::partial_hits({hit(0, 10, 110, .6, 100), hit(0, 15, 105, .6, 90)}, {}, &skipped);
        expect(chosen.size() == 1 && chosen[0].score == 100, "overlapping partial segments keep the higher score");
        const std::string stockholm = dir + "/x.sto";
        std::ofstream(stockholm) << "# STOCKHOLM 1.0\nq AC\n#=GR q PP 9*\n#=GC RF xx\n\nq gT\n#=GR q PP *8\n#=GC RF .x\n//\n";
        const auto parsed = rabbit_tree::marker::read_stockholm(stockholm);
        expect(parsed.sequences.at("q") == "ACgT" && parsed.posterior.at("q") == "9**8" && parsed.rf == "xx.x",
               "interleaved Stockholm rows are joined");
        const auto projected = rabbit_tree::marker::project_columns("ggA-CtGTaa", "**9.9*8***", "..xxx.xx..", "GGACTGTAA", 5, 0, 5, true);
        expect(projected == "A-C-T", "a profile path keeps confident match columns");
    }
    {
        // One palindromic query seed has two orientations per posting. Repeated
        // positions count separately; an identical reference in one gene counts once.
        using rabbit_tree::marker::Index;
        Index index({{"a","ACGTACGTACGT"},{"a","ACGTACGTACGT"},{"b","ACGTACGT"}},8,64,3,0);
        const auto path = dir + "/postings.fna";
        std::ofstream(path) << ">query\nACGTACGT\n";
        const auto all = index.collect({path},1);
        const auto& hits = all.results()[0];
        expect(index.stats().reference_occurrences == 6 && hits.anchors == 6 &&
               hits.gene_anchors[0] == 4 && hits.gene_anchors[1] == 2 && all.windows() == 0,
               "short strands preserve posting counts and do not form a chain");
        const auto restricted = index.collect({path},1,{{"b"}});
        expect(restricted.results()[0].anchors == 2 && restricted.results()[0].gene_anchors[0] == 0,
               "filtered postings retain the requested gene only");
    }
    if (failures) std::cerr << failures << " marker checks failed\n";
    return failures ? 1 : 0;
}
