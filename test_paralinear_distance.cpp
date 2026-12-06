#include "paralinear_distance.h"
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>

using namespace rabbit_tree::paralinear;

static void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

// Independent scalar oracle: no base_index/encode/bitplanes used.
static Joint scalar(const std::string& a, const std::string& b) {
    Joint counts{};
    const std::string alphabet = "ACGT", lower = "acgt";
    for (size_t i = 0; i < a.size(); ++i) {
        size_t x = alphabet.find(a[i]), y = alphabet.find(b[i]);
        if (x == std::string::npos) x = lower.find(a[i]);
        if (y == std::string::npos) y = lower.find(b[i]);
        if (x != std::string::npos && y != std::string::npos) ++counts[4 * x + y];
    }
    return counts;
}

int main(int argc, char** argv) {
    try {
        std::mt19937_64 rng(20261206);
        std::vector<Sequence> sequences;
        const std::string alphabet = "ACGTacgtN?-RY.";
        for (size_t n : {0U, 1U, 63U, 64U, 65U, 129U, 14220U}) {
            for (size_t trial = 0; trial < 12; ++trial) {
                std::string a(n, 'A'), b(n, 'A');
                for (size_t i = 0; i < n; ++i) {
                    a[i] = alphabet[rng() % alphabet.size()];
                    b[i] = rng() % 5 ? a[i] : alphabet[rng() % alphabet.size()];
                }
                auto x = encode(a), y = encode(b);
                const auto expected = scalar(a, b);
                require(joint_counts(x, y) == expected, "Joint bit counts differ from scalar");
                const auto reverse = joint_counts(y, x);
                for (size_t i = 0; i < 4; ++i) for (size_t j = 0; j < 4; ++j)
                    require(expected[4*i+j] == reverse[4*j+i], "Joint transpose mismatch");
                const auto d = compare(x,y), e = compare(y,x);
                require(d.status == e.status, "Symmetric status mismatch");
                if (d.valid()) require(std::abs(d.distance-e.distance)<1e-12, "Symmetric distance mismatch");
                if (n == 14220) { sequences.push_back(x); sequences.push_back(y); }
            }
        }
        Joint jc{};
        for (size_t i = 0; i < 4; ++i) for (size_t j = 0; j < 4; ++j) jc[4*i+j] = i==j ? 70 : 10;
        const auto d = from_joint(jc);
        require(d.valid() && std::abs(d.distance+0.75*std::log(0.6))<1e-13,
                "Paralinear does not recover exact JC table distance");
        for (const std::string text : {"AAAAAACCGT", "AAAA", "ACG", "acggggggt"}) {
            const auto value = compare(encode(text),encode(text));
            require(value.status==Status::identical && value.distance==0, "Identical composition case nonzero");
        }
        require(compare(encode("N--"),encode("ACG")).status==Status::no_overlap, "No overlap accepted");
        require(compare(encode("AAA"),encode("AAC")).status==Status::zero_marginal, "Zero marginal accepted");
        const auto missing = compare(encode("AA??CCN"),encode("AAN-CCG"));
        require(missing.status==Status::identical && missing.overlap==4 && missing.distance==0,
                "Pairwise deletion did not preserve observed identity");
        Joint rank_one; rank_one.fill(7);
        require(from_joint(rank_one).status==Status::nonpositive_determinant, "Singular joint accepted");
        Joint odd_permutation{}; odd_permutation[1]=odd_permutation[4]=odd_permutation[10]=odd_permutation[15]=10;
        require(from_joint(odd_permutation).status==Status::nonpositive_determinant, "Negative determinant accepted");
        bool caught=false;
        try { compare(encode("AA"),encode("A")); } catch(const std::invalid_argument&) { caught=true; }
        require(caught,"Unequal alignment lengths accepted");
        for(const std::string text : {"AU", "AX", "AT0", "AC*", "AC>", "AC "}) {
            caught=false;
            try { encode(text); } catch(const std::invalid_argument&) { caught=true; }
            require(caught,"Non-DNA symbol silently treated as missing");
        }
        const auto ambiguous=encode("RYSWKMBDHVNryswkmbdhvn-?.");
        require(compare(ambiguous,ambiguous).status==Status::no_overlap,"Valid IUPAC missing symbol rejected");
        const auto serial=matrix(sequences,1), parallel=matrix(sequences,4);
        require(serial.size()==parallel.size(),"Matrix size differs by threads");
        for(size_t i=0;i<serial.size();++i) {
            require(serial[i].status==parallel[i].status && serial[i].overlap==parallel[i].overlap,
                    "Matrix count/status depends on threads");
            require(serial[i].valid() ? serial[i].distance==parallel[i].distance :
                    std::isnan(serial[i].distance)==std::isnan(parallel[i].distance),
                    "Matrix distance depends on threads");
        }
        if(argc==2) {
            std::ofstream out(argv[1]); out << std::setprecision(17);
            out << "status\tdistance";
            for(size_t k=0;k<16;++k)out<<"\tc"<<k;
            out<<'\n';
            // Dense random joint tables and diagonally enriched tables. Independent
            // numpy.slogdet validation is performed outside this C++ implementation.
            for(size_t trial=0;trial<2000;++trial) {
                Joint table{};
                for(size_t i=0;i<4;++i)for(size_t j=0;j<4;++j)
                    table[4*i+j]=rng()%1000 + (trial%2 && i==j ? 5000 : 0);
                const auto value=from_joint(table);
                out<<status_name(value.status)<<'\t'<<value.distance;
                for(auto c:table)out<<'\t'<<c;
                out<<'\n';
            }
            if(!out)throw std::runtime_error("Cannot write determinant fixtures");
        }
        std::cout << "Paralinear scalar/JC/identity/symmetry/missing/singular/threads tests passed\n";
        return 0;
    } catch(const std::exception& e) { std::cerr<<e.what()<<'\n';return 1; }
}
