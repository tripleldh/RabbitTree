#ifndef RABBIT_BINDASH_COMPONENTS_H
#define RABBIT_BINDASH_COMPONENTS_H

#include <cstdint>
#include <vector>

namespace rabbit_bindash {
struct Prepared;


// Exact connected components of the complete BinDash graph with d <= cutoff.
// Not an MST: no weights/edges are retained. Already connected pairs may be
// skipped, and a distance test may stop as soon as its threshold is decided.
// IDs are canonicalized by first input member, independent of scheduling.
std::vector<uint32_t> connectedComponents(const Prepared& prepared, int threads,
    double cutoff);
}
#endif
