#pragma once

// A FASTA reader that a thread keeps from input to input.
//
// kseq grows its sequence buffer by doubling and frees it with the reader.
// A reader per input therefore maps, extends and unmaps megabytes for every
// genome. Each of those calls changes the address space of the process: it
// waits for the page faults of all other threads and holds up new ones, and
// the buffer it returns must be faulted in again for the next input. With
// 128 threads reading genomes this is where they wait, and on a busy machine
// a thread descheduled in between stalls all of them.
//
// Here the buffers stay: room for a bacterial chromosome is taken once
// (address space until it is used), a longer contig extends it once, and
// the memory already touched is simply written again.

#include <cstdlib>
#include <string>
#include <string_view>
#include <zlib.h>
#include "kseq.h"

#ifndef RABBIT_TREE_KSEQ_DEFINED
#define RABBIT_TREE_KSEQ_DEFINED
KSEQ_INIT(gzFile, gzread)
#endif

namespace rabbit_tree {

class FastaReader {
    kseq_t* record_ = nullptr;
    gzFile file_ = nullptr;
    char* spare_ = nullptr; // sequence buffer obtained ahead of the first input
    bool leased_ = false;
    static constexpr size_t room_ = size_t(1) << 24;
    static FastaReader& local() { static thread_local FastaReader reader; return reader; }
public:
    FastaReader() = default;
    FastaReader(const FastaReader&) = delete;
    FastaReader& operator=(const FastaReader&) = delete;
    ~FastaReader() { close(); if (record_) kseq_destroy(record_); std::free(spare_); }

    // The reader of the calling thread for the lifetime of the lease; the
    // thread keeps it until it ends. Should the thread already be reading
    // (a task started inside another one's read), the lease is a reader of
    // its own. The input is closed when the lease ends, also by an exception.
    class Lease {
        FastaReader* reader_;
        bool own_;
    public:
        Lease() : reader_(&local()), own_(reader_->leased_) {
            if (own_) reader_ = new FastaReader;
            else reader_->leased_ = true;
        }
        Lease(const Lease&) = delete;
        Lease& operator=(const Lease&) = delete;
        ~Lease() {
            if (own_) delete reader_;
            else { reader_->close(); reader_->leased_ = false; }
        }
        FastaReader& reader() const { return *reader_; }
    };

    // Takes the sequence buffer now rather than at the first input.
    void prepare() { if (!record_ && !spare_) spare_ = static_cast<char*>(std::malloc(room_)); }

    // Closes the input read before, if any. False when the file cannot be opened.
    bool open(const std::string& path) {
        close();
        file_ = gzopen(path.c_str(), "rb");
        if (!file_) return false;
        if (!record_) {
            record_ = kseq_init(file_);
            prepare();
            if (spare_) { record_->seq.s = spare_; record_->seq.m = room_; spare_ = nullptr; }
        } else {
            record_->f->f = file_;
            kseq_rewind(record_);
        }
        return true;
    }
    // kseq status: the sequence length, -1 at the end, below -1 when malformed.
    int next() { return int(kseq_read(record_)); }
    std::string_view name() const { return std::string_view(record_->name.s, record_->name.l); }
    std::string_view sequence() const { return std::string_view(record_->seq.s, record_->seq.l); }
    const char* bases() const { return record_->seq.s; }
    // True when the compressed stream reported an error.
    bool failed() const { int error = 0; gzerror(file_, &error); return error != Z_OK && error != Z_STREAM_END; }
    void close() { if (file_) { gzclose(file_); file_ = nullptr; } }
};

} // namespace rabbit_tree
