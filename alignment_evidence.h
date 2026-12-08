#pragma once

// Pairwise p-distances read directly from an aligned FASTA. The Sketch stage
// still decides grouping and backbone membership; this evidence only replaces
// the distances used for the backbone DNJ matrix and for query placement.
// Distances are computed on demand, so no n-by-n matrix is ever stored.
#include "phylip_rows.h"
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>
#include <vector>

namespace rabbit_tree {

class AlignmentEvidence {
public:
    static constexpr uint8_t kMissing = 0xff;

    // FASTA record names in file order (headers only).
    static std::vector<std::string> header_labels(const std::string& path) {
        std::ifstream input(path);
        if (!input) throw std::runtime_error("Cannot read evidence alignment: " + path);
        std::vector<std::string> names;
        for (std::string line; std::getline(input, line);)
            if (!line.empty() && line[0] == '>') names.push_back(line.substr(1, line.find_first_of(" \t\r", 1) - 1));
        return names;
    }

    // Rows are stored in `labels` order; every label must occur exactly once.
    static AlignmentEvidence read(const std::string& path, const std::vector<std::string>& labels, bool protein) {
        std::ifstream input(path);
        if (!input) throw std::runtime_error("Cannot read evidence alignment: " + path);
        std::vector<std::string> names, rows;
        for (std::string line; std::getline(input, line);) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            if (line.empty()) continue;
            if (line[0] == '>') { names.push_back(line.substr(1, line.find_first_of(" \t", 1) - 1)); rows.emplace_back(); }
            else if (rows.empty()) throw std::runtime_error("Evidence alignment does not start with a FASTA header");
            else rows.back() += line;
        }
        if (names != labels) throw std::runtime_error("Evidence alignment labels differ from the sample manifest order");
        AlignmentEvidence e;
        e.n_ = uint32_t(rows.size()); e.columns_ = rows.empty() ? 0 : rows[0].size();
        if (!e.columns_) throw std::runtime_error("Empty evidence alignment");
        e.stride_ = (e.columns_ + 63) / 64 * 64;
        e.codes_.assign(size_t(e.n_) * e.stride_, kMissing);
        uint8_t table[256];
        for (int c = 0; c < 256; ++c) table[c] = kMissing;
        const std::string alphabet = protein ? "ARNDCQEGHILKMFPSTWYV" : "ACGT";
        for (size_t i = 0; i < alphabet.size(); ++i) {
            table[uint8_t(alphabet[i])] = uint8_t(i); table[uint8_t(alphabet[i] | 0x20)] = uint8_t(i);
        }
        if (!protein) table[uint8_t('U')] = table[uint8_t('u')] = 3;
        for (uint32_t i = 0; i < e.n_; ++i) {
            if (rows[i].size() != e.columns_) throw std::runtime_error("Evidence alignment rows have different lengths");
            uint8_t* row = &e.codes_[size_t(i) * e.stride_];
            for (size_t j = 0; j < e.columns_; ++j) row[j] = table[uint8_t(rows[i][j])];
        }
        return e;
    }

    uint32_t size() const { return n_; }
    size_t columns() const { return columns_; }

    // Mismatches over columns observed in both rows; 1 when nothing is shared.
    double distance(uint32_t i, uint32_t j) const {
        const uint8_t* a = &codes_[size_t(i) * stride_]; const uint8_t* b = &codes_[size_t(j) * stride_];
        uint64_t shared = 0, different = 0;
        for (size_t block = 0; block < stride_; block += 64) {
            uint8_t s = 0, d = 0; // at most 64 per block
            for (size_t k = 0; k < 64; ++k) {
                const uint8_t both = uint8_t((a[block + k] != kMissing) & (b[block + k] != kMissing));
                s += both; d += uint8_t(both & (a[block + k] != b[block + k]));
            }
            shared += s; different += d;
        }
        return shared ? double(different) / double(shared) : 1.0;
    }

    // Strict lower-triangular PHYLIP over the listed rows.
    void matrix(const std::string& path, const std::vector<uint32_t>& ids, const std::vector<std::string>& labels, int threads) const {
        write_lower_phylip(path, ids.size(), [&](size_t i) -> const std::string& { return labels[ids[i]]; },
                           [&](size_t i, size_t j) { return distance(ids[i], ids[j]); }, threads);
    }

private:
    uint32_t n_ = 0; size_t columns_ = 0, stride_ = 0;
    std::vector<uint8_t> codes_;
};

} // namespace rabbit_tree
