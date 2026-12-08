#pragma once

// Within-group likelihood evidence. Every member of a Sketch group stores the
// same shared core windows (32 two-bit bases per word). Only columns that vary
// inside the group carry topology information, so the DNA alignment handed to
// the likelihood engine keeps just those, thinned evenly when the group is so
// large that all of them would not fit the engine's memory budget.
#include <algorithm>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

namespace rabbit_tree {

struct GroupAlignment {
    size_t columns = 0;          // all core columns of the group
    size_t variable = 0;         // columns that differ between members
    std::vector<std::string> rows;  // one string per member, `rows[i].size() <= max_columns`
};

// `members[i]` is the core row of member i; all rows have the same length.
inline GroupAlignment variable_columns(const std::vector<const std::vector<uint64_t>*>& members, size_t max_columns, int workers) {
    GroupAlignment out;
    if (members.empty() || !max_columns) throw std::invalid_argument("Invalid group alignment request");
    const size_t words = members[0]->size();
    for (const auto* row : members)
        if (row->size() != words) throw std::invalid_argument("Core rows of one group differ in length");
    out.columns = words * 32;
    // Bit p of 4 * w + base is set when base `b` occurs at position p of word w.
    std::vector<uint8_t> variable(words * 32, 0);
    #pragma omp parallel for num_threads(workers) schedule(static) if (workers > 1)
    for (long w = 0; w < long(words); ++w) {
        uint8_t seen[32] = {};
        for (const auto* row : members) {
            const uint64_t word = (*row)[size_t(w)];
            for (unsigned p = 0; p < 32; ++p) seen[p] |= uint8_t(1u << ((word >> (2 * p)) & 3));
        }
        for (unsigned p = 0; p < 32; ++p) variable[size_t(w) * 32 + p] = (seen[p] & (seen[p] - 1)) != 0;
    }
    std::vector<size_t> columns;
    for (size_t c = 0; c < variable.size(); ++c) if (variable[c]) columns.push_back(c);
    out.variable = columns.size();
    if (columns.size() > max_columns) {
        std::vector<size_t> thinned(max_columns);
        for (size_t j = 0; j < max_columns; ++j) thinned[j] = columns[j * columns.size() / max_columns];
        columns.swap(thinned);
    }
    static const char letters[] = "ACGT";
    out.rows.assign(members.size(), std::string(columns.size(), 'A'));
    #pragma omp parallel for num_threads(workers) schedule(static) if (workers > 1)
    for (long i = 0; i < long(members.size()); ++i) {
        const auto& row = *members[size_t(i)];
        auto& text = out.rows[size_t(i)];
        for (size_t j = 0; j < columns.size(); ++j) text[j] = letters[(row[columns[j] / 32] >> (2 * (columns[j] % 32))) & 3];
    }
    return out;
}

}  // namespace rabbit_tree
