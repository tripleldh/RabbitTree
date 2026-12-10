#pragma once

namespace rabbit_tree {

// The restricted DNA-profile worker used by the marker stage. A fresh worker
// owns its DP high-water mark until the search batch exits.
bool has_nhmmer_kernel();
void search_nhmmer_batch(const char* profile, const char* fasta,
                         const char* table, const char* alignment_report);
}
