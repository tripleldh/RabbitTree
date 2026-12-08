#pragma once

#include <algorithm>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace rabbit_tree {

// Writes the strict lower triangle of a distance matrix as PHYLIP text:
// the number of rows, then per row its label and, tab-separated, the
// distances to the rows before it with seventeen significant digits.
// distance(i, j) is called for j < i, from several threads at once. The
// rows are computed and formatted 128 at a time in parallel and written in
// order; formatting was most of the time when one thread did it alone.
template<class Label, class Distance>
void write_lower_phylip(const std::string& path, size_t n, Label label, Distance distance, int threads) {
    std::ofstream output(path);
    if (!output) throw std::runtime_error("cannot create PHYLIP matrix");
    output << n << '\n';
    const size_t batch = 128;
    std::vector<std::string> text(batch);
    for (size_t begin = 0; begin < n; begin += batch) {
        const size_t end = std::min(n, begin + batch);
        #pragma omp parallel for num_threads(threads) schedule(dynamic)
        for (size_t i = begin; i < end; ++i) {
            std::string& row = text[i - begin];
            row.assign(label(i));
            char number[40];
            for (size_t j = 0; j < i; ++j) {
                number[0] = '\t';
                const int length = std::snprintf(number + 1, sizeof number - 1, "%.17g", double(distance(i, j)));
                row.append(number, size_t(length) + 1);
            }
            row.push_back('\n');
        }
        for (size_t i = begin; i < end; ++i) output.write(text[i - begin].data(), std::streamsize(text[i - begin].size()));
    }
    output.close();
    if (!output) throw std::runtime_error("PHYLIP matrix write failed");
}

} // namespace rabbit_tree
