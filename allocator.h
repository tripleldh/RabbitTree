#pragma once

// Allocator settings for the multithreaded command-line programs.
//
// glibc gives every thread an arena of 64 MB heaps and, by default, makes a
// heap usable a few pages at a time (mprotect) as the thread allocates, and
// serves every block of 128 KB or more by mapping and unmapping it. Each of
// those calls changes the address space of the process: it waits for the
// page faults of all other threads and holds up new ones, and what was
// unmapped is faulted in again by the next block. With 128 threads that
// read, sketch and index genomes, a quarter of them were waiting there.
//
// With these settings a heap is usable as a whole from the start, blocks
// below 32 MB come from the heaps, and memory is returned in large pieces
// only. Nothing is touched before it is used, so resident memory follows
// what the program holds, as before. Measured on the groups stage of 10,000
// genomes: system time 150-210 s -> about 80 s, page faults 3.1-3.8 M ->
// about 2 M, groups ready after 5.9 s instead of 7.0-7.8 s, peak resident
// memory 5.50 -> 5.55 GiB, output identical.

#include <cstdlib>
#if defined(__GLIBC__)
#include <malloc.h>
#endif

namespace rabbit_tree {

// To be called once, before the program starts threads.
inline void settle_allocator() {
#if defined(__GLIBC__)
    mallopt(M_TOP_PAD, 64 << 20);
    mallopt(M_MMAP_THRESHOLD, 32 << 20);
    mallopt(M_TRIM_THRESHOLD, 128 << 20);
#endif
}

// Returns to the system what the stages that have ended freed. The heaps of
// their threads keep it otherwise, and the next stage would lay its own
// working memory out beside it.
inline void settle_freed_memory() {
#if defined(__GLIBC__)
    malloc_trim(0);
#endif
}

} // namespace rabbit_tree
