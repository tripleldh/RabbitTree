// rabbittree-ml-refine: the likelihood refinement stage of rabbittree on its
// own, for an alignment and a start tree given as files.
#include "allocator.h"
#include "ml_refine.h"

#include <iostream>
#include <map>
#include <stdexcept>

using rabbit_tree::ml::RefineOptions;

int main(int argc, char** argv) {
    rabbit_tree::settle_allocator();
    try {
        std::map<std::string, std::string> given;
        for (int i = 1; i < argc; ++i) {
            const std::string key = argv[i];
            if (key == "--help" || key == "-h") {
                std::cout << "rabbittree-ml-refine --alignment ALN.fasta --type dna|protein --tree START.nwk --output OUT.nwk --report OUT.json\n"
                             "  [--threads 32] [--model-sites 0 (auto: 4096 DNA, 2048 protein)] [--branch-passes 3] [--max-rounds 60] [--fit-budget 512] [--outer 3] [--converge 0]\n"
                             "  [--checkpoint-tree FILE: tree after NNI convergence, before SPR]\n"
                             "  [--constant-sites N: constant columns omitted from the alignment (spread over the states by frequency)]\n"
                             "  [--outside FILE: root the output by least-squares placement of the lineage whose distances to every leaf\n"
                             "   are listed in FILE (name<TAB>distance)]\n"
                             "  [--spr-radius 0 --spr-rounds 0 --spr-sites 0 --spr-budget 384] [--frequencies model|empirical] [--search 1]\n";
                return 0;
            }
            if (i + 1 == argc || key.rfind("--", 0) != 0 || given.count(key)) throw std::runtime_error("Invalid or duplicate option: " + key);
            given[key] = argv[++i];
        }
        RefineOptions o;
        auto real = [&](const char* key, double& target) {
            auto it = given.find(key); if (it == given.end()) return;
            size_t end = 0; const double value = std::stod(it->second, &end);
            if (end != it->second.size()) throw std::runtime_error(std::string("Invalid ") + key);
            target = value; given.erase(it);
        };
        auto text = [&](const char* key, std::string& target, bool required) {
            auto it = given.find(key);
            if (it == given.end()) { if (required) throw std::runtime_error(std::string("Missing ") + key); return; }
            target = it->second; given.erase(it);
        };
        auto integer = [&](const char* key, int& target, int low, int high) {
            auto it = given.find(key); if (it == given.end()) return;
            size_t end = 0; const int value = std::stoi(it->second, &end);
            if (end != it->second.size() || value < low || value > high) throw std::runtime_error(std::string("Invalid ") + key);
            target = value; given.erase(it);
        };
        text("--alignment", o.alignment, true); text("--tree", o.tree, true); text("--output", o.output, true); text("--report", o.report, true);
        text("--type", o.type, false); text("--frequencies", o.frequencies, false);
        text("--checkpoint-tree", o.checkpoint, false); real("--converge", o.converge);
        text("--outside", o.outside, false); real("--constant-sites", o.constant_sites);
        integer("--threads", o.threads, 1, 1024); integer("--model-sites", o.model_sites, 0, 100000000);
        integer("--branch-passes", o.branch_passes, 0, 50); integer("--max-rounds", o.max_rounds, 0, 1000);
        integer("--fit-budget", o.fit_budget, 1, 1000000); integer("--outer", o.outer, 1, 20);
        integer("--spr-radius", o.spr_radius, 0, 30); integer("--spr-rounds", o.spr_rounds, 0, 100);
        integer("--spr-sites", o.spr_sites, 0, 100000000); integer("--spr-budget", o.spr_budget, 1, 1000000);
        int search = 1; integer("--search", search, 0, 1); o.search = search != 0;
        if (!given.empty()) throw std::runtime_error("Unknown option: " + given.begin()->first);
        if (o.type != "dna" && o.type != "protein") throw std::runtime_error("--type must be dna or protein");
        if (o.frequencies != "model" && o.frequencies != "empirical") throw std::runtime_error("--frequencies must be model or empirical");
        rabbit_tree::ml::refine(o, std::cerr);
        return 0;
    } catch (const std::exception& error) { std::cerr << "ml_refine: " << error.what() << '\n'; return 1; }
}
