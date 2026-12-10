// Exercise the same worker and report parser used by the CLI. Compare the
// original 3.4 executable's raw hit rows and complete per-hit annotations.
#include "process.h"
#include <algorithm>
#include <fstream>
#include <iostream>
#include <sstream>

namespace {
std::string read(const std::string& path) {
    std::ifstream input(path);
    if (!input) throw std::runtime_error("Cannot open " + path);
    return {std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>()};
}
std::vector<std::string> hit_rows(const std::string& path) {
    std::istringstream input(read(path));
    std::string line;
    std::vector<std::string> result;
    while (std::getline(input, line))
        if (!line.empty() && line.front() != '#') result.push_back(line);
    return result;
}
std::string annotations(const std::string& path) {
    const auto text = read(path);
    const auto first = text.find("Annotation for each hit");
    auto last = text.find("Internal pipeline statistics summary:", first);
    if (last == std::string::npos) last = text.find("\n//", first);
    if (first == std::string::npos || last == std::string::npos || text.find("\n[ok]\n", last) == std::string::npos)
        throw std::runtime_error("Incomplete report " + path);
    return text.substr(first, text.find_last_not_of("\r\n", last - 1) + 1 - first);
}
void run(std::vector<std::string> args) {
    rabbit_tree::Command cmd;
    cmd.arguments = std::move(args);
    cmd.timeout = 60;
    rabbit_tree::run_command(cmd);
}
}

int main(int argc, char** argv) {
    if (argc != 4) return 2;
    try {
        const std::string dir = argv[1], library = argv[2], reference = argv[3];
        const auto profile = library + "/profiles/rplB.hmm";
        std::istringstream refs(read(library + "/reference_dna/rplB.fna"));
        std::string gene, line;
        std::getline(refs, line);
        while (std::getline(refs, line) && !line.empty() && line.front() != '>') gene += line;
        if (gene.size() < 360) throw std::runtime_error("Missing test marker");
        std::string reverse;
        for (auto it = gene.rbegin(); it != gene.rend(); ++it)
            reverse += std::string("TGCA").at(std::string("ACGT").find(*it));
        auto mutated = gene;
        mutated.erase(120, 6);
        mutated.insert(280, "TCG");
        mutated.replace(310, 3, "NRY");
        for (bool with_hits : {false, true}) {
            const std::string fasta = dir + "/input.fna";
            {
                std::ofstream out(fasta);
                out << ">background\n" << std::string(800, 'N') << '\n';
                if (with_hits) {
                    out << ">mutated\n" << mutated << "\n>reverse\n" << reverse << "\n>boundary\n"
                        << std::string(256 * 1024 - gene.size() / 2, 'N') << gene
                        << std::string(1500, 'N') << reverse << '\n';
                }
            }
            const auto original = dir + "/external", embedded = dir + "/cpp";
            run({reference, "--cpu", "0", "--seed", "42", "--dna", "--tformat", "fasta",
                 "-Z", "10", "-E", "1e-7", "--incE", "1e-7", "--notextw",
                 "--tblout", original + ".tbl", "-o", original + ".out", profile, fasta});
            run({"./rabbittree", "--nhmmer-batch", profile, fasta, embedded + ".tbl", embedded + ".out"});
            const auto expect = hit_rows(original + ".tbl");
            if (with_hits ? expect.size() < 4 : !expect.empty()) throw std::runtime_error("Unexpected fixture hit count");
            if (expect != hit_rows(embedded + ".tbl") || annotations(original + ".out") != annotations(embedded + ".out"))
                throw std::runtime_error("Hit table or alignment differs from nhmmer");
            run({"./rabbittree", "--nhmmer-batch", profile, fasta, embedded + ".noali.tbl", "-"});
            if (expect != hit_rows(embedded + ".noali.tbl")) throw std::runtime_error("Table-only search differs");
        }
        std::cout << "nhmmer 3.4 hit rows and posterior alignments agree\n";
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
