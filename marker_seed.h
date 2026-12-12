#pragma once

// Positional seed windows for the linked nucleotide profile search.
#include <sys/stat.h>
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_set>
#include <unordered_map>
#include <vector>
#include <omp.h>
#include <cstdlib>
#include <type_traits>
#include <atomic>
#include <memory>
#include <string_view>
#include <zlib.h>
#ifdef __BMI2__
#include <immintrin.h>
#endif
#include "fasta_reader.h"

namespace rabbit_tree { namespace marker {
inline int base(unsigned char c) {
    switch (c) { case 'A': case 'a': return 0; case 'C': case 'c': return 1;
        case 'G': case 'g': return 2; case 'T': case 't': return 3; default: return -1; }
}
// A seed reads `weight` of `span` consecutive bases. The pattern reads the
// same from both ends, so the seed of a stretch and that of its reverse
// complement hold the same bases and one canonical code serves both strands.
struct Seed {
    int span=0,weight=0;
    uint64_t sampled=0; // two bits per read base
    Seed()=default;
    explicit Seed(const std::string& pattern) : span(int(pattern.size())) {
        if (span<1 || span>32) throw std::invalid_argument("Seed pattern must span 1..32 bases");
        for (int i=0;i<span;++i) {
            if (pattern[i]!='0' && pattern[i]!='1') throw std::invalid_argument("Seed pattern must consist of 0 and 1");
            if (pattern[i]!=pattern[span-1-i]) throw std::invalid_argument("Seed pattern must read the same from both ends");
            if (pattern[i]=='1') { ++weight; sampled|=3ULL<<(2*(span-1-i)); }
        }
        if (pattern[0]!='1') throw std::invalid_argument("Seed pattern must begin and end with a read base");
    }
    uint32_t code(uint64_t word) const {
#ifdef __BMI2__
        return uint32_t(_pext_u64(word,sampled));
#else
        uint64_t out=0; int at=0;
        for (uint64_t rest=sampled;rest;rest&=rest-1) out|=((word>>__builtin_ctzll(rest))&1)<<at++;
        return uint32_t(out);
#endif
    }
};
template<class F> void kmers(std::string_view s, const Seed& seed, F use) {
    const int span=seed.span;
    const uint64_t mask=span==32 ? ~0ULL : (1ULL<<(2*span))-1;
    uint64_t f=0,r=0; int valid=0;
    for (size_t i=0;i<s.size();++i) {
        int b=base(s[i]);
        if (b<0) { f=r=0; valid=0; continue; }
        f=((f<<2)|uint64_t(b))&mask; r=(r>>2)|(uint64_t(3-b)<<(2*(span-1)));
        if (++valid>=span) {
            const uint32_t forward=seed.code(f),reverse=seed.code(r);
            use(std::min(forward,reverse), uint32_t(i+1-span), forward>reverse, forward==reverse);
        }
    }
}
using Reader = rabbit_tree::FastaReader;
struct Reference { std::string gene, sequence; };
struct Occurrence { uint32_t ref,pos_orientation; };
struct Anchor { int64_t diagonal; uint32_t qpos; };
// The sorted anchors of one reference strand, read from their packed form:
// (diagonal + reference length) above, contig position below.
struct Hits {
    const uint64_t* keys; size_t count; int64_t shift;
    size_t size() const { return count; }
    Anchor operator[](size_t t) const { return {int64_t(keys[t]>>32)-shift,uint32_t(keys[t])}; }
};
struct Interval { uint32_t gene; int64_t start,end; };
// What a scan keeps, appended to large blocks that never move: a thread
// stores its windows without going to the allocator, and through it to the
// address space of the process, for every one of them.
class Slab {
    std::vector<std::unique_ptr<char[]>> blocks_;
    char* at_=nullptr; size_t room_=0;
public:
    // Address space; only what is written becomes memory.
    static constexpr size_t block=size_t(16)<<20;
    void prepare() { if (!room_) take(0,1); }
    void* take(size_t bytes,size_t align) {
        size_t pad=(align-reinterpret_cast<uintptr_t>(at_)%align)%align;
        if (pad+bytes>room_ || !at_) {
            room_=std::max(block,bytes); pad=0;
            blocks_.emplace_back(new char[room_]); at_=blocks_.back().get();
        }
        char* taken=at_+pad;
        at_=taken+bytes; room_-=pad+bytes;
        return taken;
    }
    std::string_view keep(std::string_view text) {
        if (text.empty()) return {};
        char* kept=static_cast<char*>(take(text.size(),1));
        std::memcpy(kept,text.data(),text.size());
        return {kept,text.size()};
    }
    // A copy of trivially copyable items, kept as long as the blocks are.
    template<class T> T* keep(const std::vector<T>& items) {
        static_assert(std::is_trivially_copyable<T>::value && std::is_trivially_destructible<T>::value,"plain data only");
        if (items.empty()) return nullptr;
        T* kept=static_cast<T*>(take(items.size()*sizeof(T),alignof(T)));
        std::memcpy(static_cast<void*>(kept),items.data(),items.size()*sizeof(T));
        return kept;
    }
    // Hands the blocks over; what was kept stays where it is.
    void move_to(std::vector<std::unique_ptr<char[]>>& owner) {
        for (auto& b:blocks_) owner.push_back(std::move(b));
        blocks_.clear(); at_=nullptr; room_=0;
    }
};
template<class T> struct Span {
    T* at=nullptr; size_t count=0;
    T* begin() const { return at; }
    T* end() const { return at+count; }
    size_t size() const { return count; }
    T& operator[](size_t i) const { return at[i]; }
};
// A window names its marker by index; contig name and DNA point into the
// text of its scan. Windows and anchor counts of an input live there too.
struct Window { uint32_t gene; std::string_view contig,sequence; uint64_t start,end,length; };
struct Result {
    Span<Window> windows; Span<uint64_t> gene_anchors;
    uint64_t bases=0, anchors=0; std::string error;
};
// The results of a scan, one per input, and the text they point into.
struct Found { std::vector<Result> results; std::vector<std::unique_ptr<char[]>> text; };
// The alignments nhmmer made of its own hits, read from a report written
// with --notextw. One entry per hit: target name, first and last aligned
// target base as printed (first > last on the reverse strand), first and
// last profile column, and one confident base per match column. Insertions
// are omitted. Missing bases and posterior codes below 9 are masked.
struct SearchAlignment { std::string target; long from,to,hmm_from,hmm_to; std::string confident; };
inline std::vector<SearchAlignment> search_alignments(const std::string& path,const std::string& model) {
    std::vector<SearchAlignment> hits;
    std::string failure;
    {
        std::string text;
        if (FILE* file=std::fopen(path.c_str(),"rb")) {
            char buffer[1<<16]; size_t got;
            while ((got=std::fread(buffer,1,sizeof buffer,file))>0) text.append(buffer,got);
            if (std::ferror(file)) failure="Cannot read "+path;
            std::fclose(file);
        } else failure="Cannot open "+path;
        const std::string_view all(text);
        size_t at=0;
        auto line=[&](std::string_view& out) {
            if (at>=all.size()) return false;
            size_t end=all.find('\n',at); if (end==std::string_view::npos) end=all.size();
            out=all.substr(at,end-at); at=end+1; return true;
        };
        auto words=[](std::string_view row,std::vector<std::string_view>& out) {
            out.clear(); size_t i=0;
            while (i<row.size()) {
                while (i<row.size() && (row[i]==' ' || row[i]=='\t' || row[i]=='\r')) ++i;
                size_t j=i; while (j<row.size() && row[j]!=' ' && row[j]!='\t' && row[j]!='\r') ++j;
                if (j>i) out.push_back(row.substr(i,j-i));
                i=j;
            }
        };
        auto number=[&](std::string_view word,long& value) {
            if (word.empty() || word.size()>18) return false;
            value=0;
            for (char c:word) { if (c<'0' || c>'9') return false; value=10*value+(c-'0'); }
            return true;
        };
        std::string_view row; std::vector<std::string_view> f;
        bool complete=false;
        while (failure.empty() && line(row)) {
            if (row.substr(0,4)=="[ok]") { complete=true; continue; }
            if (row.substr(0,3)!=">> ") continue;
            words(row.substr(3),f);
            if (f.empty()) { failure="Hit without a target name in "+path; break; }
            const std::string target(f[0]);
            long hf=0,ht=0,af=0,ae=0; bool found=false;
            // The row of the hit follows two heading lines.
            for (int k=0;k<3 && line(row);++k) {
                words(row,f);
                if (f.size()>=15 && (f[0]=="!" || f[0]=="?")) {
                    found=number(f[4],hf) && number(f[5],ht) && number(f[7],af) && number(f[8],ae); break;
                }
            }
            if (!found || hf<1 || ht<hf) { failure="Malformed hit of "+target+" in "+path; break; }
            // Optional annotation lines precede the profile line.
            std::string_view consensus; found=false;
            while (line(row)) {
                if (row.substr(0,3)==">> ") break;
                words(row,f);
                long a,b;
                if (f.size()==4 && f[0]==model && number(f[1],a) && number(f[3],b) && a==hf && b==ht) { consensus=f[2]; found=true; break; }
            }
            std::string_view bases,codes; long a=0,b=0;
            if (found) {
                found=line(row) && line(row); // the line between the two holds the matches
                if (found) { words(row,f); found=f.size()==4 && f[0]==target && number(f[1],a) && number(f[3],b) && a==af && b==ae; if (found) bases=f[2]; }
                if (found) { found=line(row); if (found) { words(row,f); found=f.size()==2 && f[1]=="PP"; if (found) codes=f[0]; } }
            }
            if (!found || bases.size()!=consensus.size() || codes.size()!=consensus.size()) { failure="Malformed alignment of "+target+" in "+path; break; }
            std::string confident; confident.reserve(size_t(ht-hf+1));
            long residues=0;
            for (size_t j=0;j<consensus.size();++j) {
                const char c=bases[j];
                if (c!='-') ++residues;
                if (consensus[j]=='.') continue;
                const char upper=c=='-' ? '-' : char(std::toupper(static_cast<unsigned char>(c)));
                confident.push_back(upper!='-' && (codes[j]=='9' || codes[j]=='*') && base(static_cast<unsigned char>(upper))>=0 ? upper : '-');
            }
            if (long(confident.size())!=ht-hf+1 || residues!=std::labs(ae-af)+1) { failure="Alignment of "+target+" does not span its coordinates in "+path; break; }
            hits.push_back({target,af,ae,hf,ht,std::move(confident)});
        }
        if (failure.empty() && !complete) failure="Incomplete search report "+path;
    }
    if (!failure.empty()) throw std::runtime_error(failure);
    return hits;
}

// Distributes the contigs of each FASTA over at most outputs.size() files of
// similar size, whole contigs only: longest first, each to the lightest
// file so far. Returns the bases written to every file; a file that would
// stay empty is not created. Existing files are never overwritten.
inline std::vector<std::vector<uint64_t>> split_contigs(
        const std::vector<std::pair<std::string,std::vector<std::string>>>& jobs,int threads) {
    if (threads<1) throw std::invalid_argument("Positive thread count required");
    for (const auto& job:jobs) if (job.second.empty()) throw std::invalid_argument("At least one output per input required");
    std::vector<std::vector<uint64_t>> sizes(jobs.size());
    std::vector<std::string> errors(jobs.size());
    {
        #pragma omp parallel for schedule(dynamic,1) num_threads(threads)
        for (size_t i=0;i<jobs.size();++i) {
            const auto& outputs=jobs[i].second;
            gzFile file=gzopen(jobs[i].first.c_str(),"rb");
            if (!file) { errors[i]="Cannot open "+jobs[i].first; continue; }
            kseq_t* record=kseq_init(file);
            std::vector<std::pair<std::string,std::string>> contigs; int status;
            while ((status=kseq_read(record))>=0) contigs.emplace_back(std::string(record->name.s,record->name.l),std::string(record->seq.s,record->seq.l));
            kseq_destroy(record); gzclose(file);
            if (status<-1 || contigs.empty()) { errors[i]=jobs[i].first+": malformed or empty FASTA"; continue; }
            std::vector<size_t> order(contigs.size());
            for (size_t c=0;c<order.size();++c) order[c]=c;
            std::stable_sort(order.begin(),order.end(),[&](size_t a,size_t b) { return contigs[a].second.size()>contigs[b].second.size(); });
            std::vector<std::vector<size_t>> members(outputs.size());
            sizes[i].assign(outputs.size(),0);
            for (size_t c:order) {
                size_t lightest=std::min_element(sizes[i].begin(),sizes[i].end())-sizes[i].begin();
                members[lightest].push_back(c); sizes[i][lightest]+=contigs[c].second.size();
            }
            for (size_t part=0;part<outputs.size() && errors[i].empty();++part) {
                if (members[part].empty()) continue;
                std::sort(members[part].begin(),members[part].end()); // input order within a file
                FILE* out=std::fopen(outputs[part].c_str(),"wx");
                if (!out) { errors[i]="Cannot create "+outputs[part]; break; }
                bool good=true;
                for (size_t c:members[part]) {
                    const auto& name=contigs[c].first; const auto& bases=contigs[c].second;
                    good=good && std::fputc('>',out)!=EOF && std::fwrite(name.data(),1,name.size(),out)==name.size() && std::fputc('\n',out)!=EOF;
                    for (size_t at=0;at<bases.size() && good;at+=80) {
                        const size_t n=std::min<size_t>(80,bases.size()-at);
                        good=std::fwrite(bases.data()+at,1,n,out)==n && std::fputc('\n',out)!=EOF;
                    }
                }
                if (std::fclose(out)!=0 || !good) errors[i]="Cannot write "+outputs[part];
            }
        }
    }
    for (const auto& error:errors) if (!error.empty()) throw std::runtime_error(error);
    return sizes;
}

// The search windows of one scan. Their DNA stays here: the caller sees
// coordinates and sizes, asks which windows repeat an earlier one, and has
// FASTA batches written straight from here. Windows are numbered through the
// inputs in the order they are listed.
class Scan {
    std::vector<Result> results_;
    std::vector<std::unique_ptr<char[]>> text_;
    std::vector<std::string> genes_;
    std::vector<std::pair<uint32_t,uint32_t>> where_; // window id -> (input, window)
    const Window& window(uint64_t id) const {
        if (id>=where_.size()) throw std::out_of_range("Unknown window");
        return results_[where_[id].first].windows[where_[id].second];
    }
public:
    Scan(const Scan&)=delete;
    Scan(Scan&&)=default;
    Scan(Found&& found,std::vector<std::string> genes) : results_(std::move(found.results)),text_(std::move(found.text)),genes_(std::move(genes)) {
        for (size_t i=0;i<results_.size();++i) for (size_t j=0;j<results_[i].windows.size();++j)
            where_.emplace_back(uint32_t(i),uint32_t(j));
    }
    // Per input. After release() the windows are gone; the counts remain.
    const std::vector<Result>& results() const { return results_; }
    // Markers, as a window names them by index.
    const std::vector<std::string>& genes() const { return genes_; }
    size_t windows() const { return where_.size(); }
    // For every window, the first window (in id order) with the same marker
    // and exactly the same DNA; a window that repeats none maps to itself.
    std::vector<uint64_t> first_identical(int threads) const {
        if (threads<1) throw std::invalid_argument("Positive thread count required");
        const size_t n=where_.size();
        std::vector<uint64_t> digest(n),first(n);
        {
            #pragma omp parallel for schedule(dynamic,64) num_threads(threads)
            for (size_t id=0;id<n;++id) {
                const Window& w=window(id);
                digest[id]=std::hash<std::string_view>()(w.sequence)*0x9e3779b97f4a7c15ULL^std::hash<uint32_t>()(w.gene);
            }
            // Equal digests only nominate candidates; the bases decide.
            std::unordered_map<uint64_t,std::vector<uint64_t>> seen;
            seen.reserve(n);
            for (size_t id=0;id<n;++id) {
                const Window& w=window(id); auto& candidates=seen[digest[id]];
                first[id]=id;
                for (uint64_t other:candidates) {
                    const Window& o=window(other);
                    if (o.gene==w.gene && o.sequence==w.sequence) { first[id]=other; break; }
                }
                if (first[id]==id) candidates.push_back(id);
            }
        }
        return first;
    }
    // One FASTA file per batch, a record per window under the given name.
    // Existing files are never overwritten.
    struct Batch { std::string path; std::vector<uint64_t> windows; std::vector<std::string> names; };
    void write(const std::vector<Batch>& batches,int threads) const {
        if (threads<1) throw std::invalid_argument("Positive thread count required");
        for (const auto& batch:batches) {
            if (batch.windows.size()!=batch.names.size()) throw std::invalid_argument("One name per window required");
            for (uint64_t id:batch.windows) window(id);
        }
        std::vector<std::string> errors(batches.size());
        {
            #pragma omp parallel for schedule(dynamic,1) num_threads(threads)
            for (size_t b=0;b<batches.size();++b) {
                const auto& path=batches[b].path;
                FILE* file=std::fopen(path.c_str(),"wx");
                if (!file) { errors[b]="Cannot create "+path; continue; }
                bool good=true;
                for (size_t j=0;j<batches[b].windows.size() && good;++j) {
                    const std::string& name=batches[b].names[j]; const std::string_view bases=window(batches[b].windows[j]).sequence;
                    good=std::fputc('>',file)!=EOF && std::fwrite(name.data(),1,name.size(),file)==name.size() && std::fputc('\n',file)!=EOF
                        && std::fwrite(bases.data(),1,bases.size(),file)==bases.size() && std::fputc('\n',file)!=EOF;
                }
                if (std::fclose(file)!=0 || !good) errors[b]="Cannot write "+path;
            }
        }
        for (const auto& error:errors) if (!error.empty()) throw std::runtime_error(error);
    }
    // Drops the windows and their DNA.
    void release() {
        for (auto& r:results_) { r.windows={}; r.gene_anchors={}; }
        text_.clear(); text_.shrink_to_fit();
        where_.clear(); where_.shrink_to_fit();
    }
};

// What an index holds, as a run reports it.
struct IndexStats {
    size_t reference_sequences=0,reference_occurrences=0,index_bytes=0;
    int k=0,span=0,band=0,minimum_nonoverlapping_seeds=0; double chance_chains_per_base=0;
    // Reference bases per marker: with the anchors of a scan they give the
    // rate at which an assembly shares seeds with a marker.
    std::vector<uint64_t> reference_bases;
};

class Index {
    int k_,band_,min_seeds_,padding_;
    Seed seed_;
    double chance_=0;
    std::vector<std::string> genes_;
    std::vector<uint32_t> gene_of_,lengths_;
    std::vector<Reference> refs_;
    // Seed codes of the references. Few of the 4^k codes occur, so the
    // occurrence lists are addressed through the rank of a code among those
    // present: one bit per code, the number of bits set before each word,
    // and one offset per present code. A scan thus stays within a few MB.
    std::vector<uint64_t> present_;
    std::vector<uint32_t> rank_,offsets_;
    std::vector<Occurrence> occurrences_;
    std::unordered_map<std::string,int> gene_padding_;
    // Shortest chain accepted for a reference strand with `anchors`
    // independent seed matches in a contig (starts at least a seed apart
    // on one diagonal, not every shifted copy of a match). Unrelated
    // sequences of similar composition still share seeds; were those
    // matches scattered at random, an anchor would start a chain of m with
    // the probability that m-1 of the others fall into its diagonal band.
    // The chain must be long enough for such chains to be expected at most
    // `chance_` times per contig base.
    int chain_length(size_t anchors,size_t contig_length,size_t reference_length) const {
        if (chance_<=0) return min_seeds_;
        const double diagonals=double(contig_length)+double(reference_length);
        const double mean=double(anchors)*(band_+1)/diagonals,allowed=chance_*double(contig_length)/double(anchors);
        // term = P(Poisson(mean) = m-1); the tail from there on is summed directly.
        double term=mean*std::exp(-mean); int m=2;
        for (;m<64;++m) {
            if (m>=min_seeds_) {
                double tail=0,next=term;
                for (int j=m;next>tail*1e-12 && j<m+200;++j) { tail+=next; next*=mean/double(j); }
                if (tail<=allowed) break;
            }
            term*=mean/double(m);
        }
        return m;
    }
    // Working memory of one scanning thread, obtained before the threads
    // start and kept from input to input.
    //
    // Arrays that grew per reference strand (a thousand of them), per input
    // or per window kept every thread at the allocator. Each such call may
    // change the address space of the process (mmap, munmap, mprotect),
    // which waits for the page faults of all other threads and holds up new
    // ones; when the machine is busy, as it is beside the Sketch group
    // stage, a thread descheduled in between stalls all of them. The scan
    // of 2882 genomes then waited far longer than it computed.
    //
    // The anchors of a contig are therefore appended to one array and
    // distributed by reference strand afterwards; arrays move to larger
    // ones without returning the old before the scan ends; and what a scan
    // keeps goes to the slab.
    struct Scratch {
        std::unique_ptr<uint64_t[]> keys,sorted; std::unique_ptr<uint32_t[]> owner;
        size_t anchors=0,capacity=0;
        std::vector<std::unique_ptr<uint64_t[]>> retired_words; std::vector<std::unique_ptr<uint32_t[]>> retired_owners;
        std::vector<size_t> first,next;
        std::vector<Interval> candidates;
        std::vector<std::pair<int64_t,int64_t>> positions; std::vector<int> dp; std::vector<int64_t> best;
        // Of the current input.
        std::vector<Window> windows; std::vector<uint64_t> gene_anchors;
        std::unordered_set<std::string> names; std::string name; std::vector<uint8_t> allowed;
        // The seed occurrences of the markers looked for in the current
        // input, when those are not all: the scan then never meets the others.
        std::vector<uint64_t> some_present; std::vector<uint32_t> some_rank,some_offsets; std::vector<Occurrence> some_occurrences;
        bool some=false;
        Slab text;
        std::atomic<size_t>* room=nullptr; // largest anchor arrays of any thread so far
        static constexpr size_t initial=size_t(1)<<21;
        void reserve(size_t wanted) {
            if (wanted<=capacity) return;
            std::unique_ptr<uint64_t[]> larger_keys(new uint64_t[wanted]),larger_sorted(new uint64_t[wanted]);
            std::unique_ptr<uint32_t[]> larger_owner(new uint32_t[wanted]);
            if (anchors) {
                std::memcpy(larger_keys.get(),keys.get(),anchors*sizeof(uint64_t));
                std::memcpy(larger_owner.get(),owner.get(),anchors*sizeof(uint32_t));
            }
            if (capacity) {
                retired_words.push_back(std::move(keys)); retired_words.push_back(std::move(sorted));
                retired_owners.push_back(std::move(owner));
            }
            keys=std::move(larger_keys); sorted=std::move(larger_sorted); owner=std::move(larger_owner);
            capacity=wanted;
        }
        // Doubles the anchor arrays, or follows another thread that already
        // met a contig with more anchors: capacity is address space only.
        void grow() {
            size_t wanted=std::max(initial,2*capacity);
            if (room) {
                size_t seen=room->load(std::memory_order_relaxed);
                wanted=std::max(wanted,seen);
                while (seen<wanted && !room->compare_exchange_weak(seen,wanted,std::memory_order_relaxed)) {}
            }
            reserve(wanted);
        }
        void prepare(size_t strands) {
            reserve(initial); text.prepare();
            first.reserve(strands+1); next.reserve(strands+1);
            candidates.reserve(1024); positions.reserve(1024); dp.reserve(1024); best.reserve(64);
            windows.reserve(1024); names.reserve(1024); name.reserve(256);
            // glibc extends the arena of a thread a few pages at a time,
            // through mprotect each time. Having it reach further once, now,
            // leaves the small allocations of the scan within what it has.
            void* reach[16];
            for (void*& piece:reach) piece=std::malloc(size_t(100)<<10);
            for (void* piece:reach) std::free(piece);
        }
    };
    void restrict(Scratch& scratch) const {
        const auto& allowed=scratch.allowed;
        auto& present=scratch.some_present; auto& rank=scratch.some_rank; auto& offsets=scratch.some_offsets; auto& kept=scratch.some_occurrences;
        present.assign(present_.size(),0); rank.resize(present_.size()); offsets.clear(); kept.clear();
        uint32_t slot=0,before=0;
        for (size_t w=0;w<present_.size();++w) {
            rank[w]=before;
            for (uint64_t word=present_[w];word;word&=word-1,++slot) {
                const size_t start=kept.size();
                for (uint32_t at=offsets_[slot];at<offsets_[slot+1];++at)
                    if (allowed[occurrences_[at].ref]) kept.push_back(occurrences_[at]);
                if (kept.size()==start) continue;
                present[w]|=word&-word; offsets.push_back(uint32_t(start)); ++before;
            }
        }
        offsets.push_back(uint32_t(kept.size()));
        scratch.some=true;
    }
    void contig(const std::string& name, std::string_view sequence, Result& out,
                Scratch& scratch) const {
        const uint64_t* const present=scratch.some ? scratch.some_present.data() : present_.data();
        const uint32_t* const rank=scratch.some ? scratch.some_rank.data() : rank_.data();
        const uint32_t* const offsets=scratch.some ? scratch.some_offsets.data() : offsets_.data();
        const Occurrence* const occurrences=scratch.some ? scratch.some_occurrences.data() : occurrences_.data();
        if (sequence.size()>uint64_t(std::numeric_limits<int32_t>::max()))
            throw std::runtime_error("Contig exceeds supported 2^31-1 bases");
        // An anchor is (diagonal, contig position) packed into one word, the
        // diagonal shifted by the reference length to be non-negative, and
        // the reference strand it belongs to.
        std::vector<Interval>& candidates=scratch.candidates;
        candidates.clear();
        scratch.anchors=0;
        kmers(sequence,seed_,[&](uint32_t code,uint32_t pos,bool orientation,bool palindrome) {
            const uint64_t word=present[code>>6],bit=1ULL<<(code&63);
            if (!(word&bit)) return;
            const uint32_t slot=rank[code>>6]+uint32_t(__builtin_popcountll(word&(bit-1)));
            for (uint32_t at=offsets[slot];at<offsets[slot+1];++at) {
                const auto& o=occurrences[at];
                // An even-length reverse-complement palindrome has no
                // orientation bit. Keep both hypotheses until chaining and
                // profile verification; never silently force it forward.
                for (int strand=0;strand<(palindrome?2:1);++strand) {
                    bool reverse=orientation!=bool(o.pos_orientation&1);
                    reverse=reverse!=bool(strand);
                    const uint32_t length=lengths_[o.ref];
                    uint32_t rpos=o.pos_orientation>>1;
                    if (reverse) rpos=length-seed_.span-rpos;
                    if (scratch.anchors==scratch.capacity) scratch.grow();
                    scratch.keys[scratch.anchors]=(uint64_t(pos)+length-rpos)<<32|pos;
                    scratch.owner[scratch.anchors++]=2*o.ref+uint32_t(reverse);
                }
            }
        });
        const size_t anchors=scratch.anchors;
        const uint64_t* const keys=scratch.keys.get(); const uint32_t* const owner=scratch.owner.get();
        out.anchors+=anchors; out.bases+=sequence.size();
        auto& gene_anchors=scratch.gene_anchors;
        // Counting sort by reference strand; each strand is then sorted on
        // its own, in cache.
        const size_t strands=2*refs_.size();
        auto& first_of=scratch.first; auto& next=scratch.next;
        first_of.assign(strands+1,0);
        for (size_t t=0;t<anchors;++t) ++first_of[owner[t]+1];
        for (size_t strand=0;strand<strands;++strand) first_of[strand+1]+=first_of[strand];
        next.assign(first_of.begin(),first_of.end()-1);
        uint64_t* const sorted=scratch.sorted.get();
        for (size_t t=0;t<anchors;++t) sorted[next[owner[t]]++]=keys[t];
        for (size_t strand=0;strand<strands;++strand) {
          const size_t found=first_of[strand+1]-first_of[strand];
          if (!found) continue;
          const uint32_t ref_index=uint32_t(strand/2);
          gene_anchors[gene_of_[ref_index]]+=found;
          // The chance calculation caps the required chain at 64.
          if (found<size_t(std::min(min_seeds_,64))) continue;
          uint64_t* const strand_keys=sorted+first_of[strand];
          const int64_t shift=lengths_[ref_index];
          std::sort(strand_keys,strand_keys+found);
          const Hits hits{strand_keys,found,shift};
          // A homologous stretch shares a seed at every base along one
          // diagonal, so the raw anchors of a match number about its
          // length. Those shifted copies are one match: the chance model
          // counts seeds whose starts are at least a seed apart, which is
          // as long a chain as the match can contain. Counting every copy
          // asks a short marker on a short contig for a longer chain than
          // its length allows, and the marker is never aligned.
          size_t independent=0; int64_t diagonal=0,taken=-1; bool open=false;
          for (size_t t=0;t<hits.size();++t) {
              const Anchor a=hits[t];
              if (!open || a.diagonal!=diagonal) { diagonal=a.diagonal; taken=-int64_t(seed_.span); open=true; }
              if (int64_t(a.qpos)>=taken+int64_t(seed_.span)) { ++independent; taken=int64_t(a.qpos); }
          }
          const int required=chain_length(independent,sequence.size(),size_t(shift));
          for (size_t first=0;first<hits.size();) {
            size_t last=first+1;
            while (last<hits.size() && hits[last].diagonal-hits[first].diagonal<=band_) ++last;
            if (last-first>=size_t(required)) {
                // Nonoverlapping seed evidence: a long run of shifted copies
                // of one exact k-mer cannot count as several independent seeds.
                auto& positions=scratch.positions; auto& dp=scratch.dp; auto& best=scratch.best;
                positions.clear();
                for (size_t t=first;t<last;++t) positions.emplace_back(hits[t].qpos,hits[t].qpos-hits[t].diagonal);
                std::sort(positions.begin(),positions.end());
                // Thresholded sparse DP. Seeds must be monotone and disjoint
                // in BOTH sequences, not three copies of one reference seed.
                // Keep only the minimum reference endpoint for each chain
                // length, activating it after the query seed is nonoverlapping.
                dp.assign(positions.size(),1);
                best.assign(required,INT64_MAX/2);
                size_t active=0; int count=1;
                for (size_t t=0;t<positions.size() && count<required;++t) {
                    while (active<t && positions[active].first+seed_.span<=positions[t].first) {
                        best[dp[active]]=std::min(best[dp[active]],positions[active].second);
                        ++active;
                    }
                    for (int length=required-1;length>=1;--length)
                        if (best[length]+seed_.span<=positions[t].second) { dp[t]=length+1; break; }
                    count=std::max(count,dp[t]);
                }
                if (count>=required) {
                    const auto& ref=refs_[ref_index];
                    int64_t pad=std::max<int64_t>(padding_,ref.sequence.size()/4);
                    auto extra=gene_padding_.find(ref.gene);
                    if (extra!=gene_padding_.end()) pad=std::max<int64_t>(pad,extra->second);
                    int64_t a=std::max<int64_t>(0,hits[first].diagonal-pad);
                    int64_t b=std::min<int64_t>(sequence.size(),hits[last-1].diagonal+ref.sequence.size()+pad);
                    if (a<b) candidates.push_back({gene_of_[ref_index],a,b});
                }
            }
            // Overlapping diagonal bands avoid a hard bin-boundary blind spot.
            size_t next=first+1;
            while (next<last && hits[next].diagonal==hits[first].diagonal) ++next;
            first=next;
          }
        }
        // By marker name, as the windows have always been listed.
        std::sort(candidates.begin(),candidates.end(),[&](const Interval& a,const Interval& b) {
            return std::tie(genes_[a.gene],a.start,a.end)<std::tie(genes_[b.gene],b.start,b.end);
        });
        std::string_view kept_name; // stored with the first window of the contig
        for (size_t i=0;i<candidates.size();) {
            auto interval=candidates[i++];
            while (i<candidates.size() && candidates[i].gene==interval.gene && candidates[i].start<=interval.end) {
                interval.end=std::max(interval.end,candidates[i++].end);
            }
            if (kept_name.data()==nullptr) kept_name=scratch.text.keep(name);
            scratch.windows.push_back({interval.gene,kept_name,scratch.text.keep(sequence.substr(interval.start,interval.end-interval.start)),
                uint64_t(interval.start),uint64_t(interval.end),uint64_t(sequence.size())});
        }
    }
public:
    // `pattern` marks which bases of a seed are read ("11011011" skips every
    // third); empty means k consecutive bases. It must read k bases.
    Index(const std::vector<std::pair<std::string,std::string>>& references,int k,int band,int seeds,int padding,
          const std::string& pattern="")
        : k_(k),band_(band),min_seeds_(seeds),padding_(padding),seed_(pattern.empty() ? std::string(size_t(std::max(k,1)),'1') : pattern) {
        if (k<8||k>13||band<0||seeds<2||padding<0||references.empty())
            throw std::invalid_argument("Require 8<=k<=13, band>=0, seeds>=2, padding>=0, nonempty reference DNA");
        if (seed_.weight!=k) throw std::invalid_argument("Seed pattern must read k bases");
        const size_t codes=size_t(1)<<(2*k);
        std::unordered_set<std::string> seen;
        for (const auto& pair:references) {
            if (pair.first.empty() || pair.second.size()<size_t(seed_.span) || pair.second.size()>uint64_t(INT32_MAX)/2)
                throw std::invalid_argument("Invalid marker reference");
            std::string seq=pair.second;
            for (auto& c:seq) { int b=base(c); if (b<0) throw std::invalid_argument("Reference must be ACGT DNA"); c="ACGT"[b]; }
            if (!seen.insert(pair.first+"\n"+seq).second) continue;
            auto known=std::find(genes_.begin(),genes_.end(),pair.first);
            gene_of_.push_back(uint32_t(known-genes_.begin()));
            if (known==genes_.end()) genes_.push_back(pair.first);
            lengths_.push_back(uint32_t(seq.size()));
            refs_.push_back({pair.first,std::move(seq)});
        }
        // Rank only the codes present in the references. Count and fill each
        // posting list in reference order, with no sorted occurrence copy.
        auto visit = [&](auto emit) {
            for (uint32_t r=0; r<refs_.size(); ++r)
                kmers(refs_[r].sequence,seed_,[&](uint32_t code,uint32_t pos,bool reverse,bool) {
                    emit(code,r,(pos<<1)|uint32_t(reverse));
                });
        };
        present_.assign((codes+63)/64,0);
        uint64_t count=0;
        visit([&](uint32_t code,uint32_t,uint32_t) {
            present_[code>>6] |= uint64_t(1) << (code&63);
            ++count;
        });
        if (count>UINT32_MAX) throw std::overflow_error("Too many reference seeds");
        rank_.resize(present_.size());
        uint32_t distinct=0;
        for (size_t w=0; w<present_.size(); ++w) {
            rank_[w]=distinct;
            distinct+=uint32_t(__builtin_popcountll(present_[w]));
        }
        auto slot = [&](uint32_t code) {
            const uint64_t lower=(uint64_t(1) << (code&63))-1;
            return rank_[code>>6]+uint32_t(__builtin_popcountll(present_[code>>6]&lower));
        };
        offsets_.assign(size_t(distinct)+1,0);
        visit([&](uint32_t code,uint32_t,uint32_t) { ++offsets_[slot(code)+1]; });
        for (size_t i=1; i<offsets_.size(); ++i) offsets_[i]+=offsets_[i-1];
        occurrences_.resize(size_t(count));
        auto next=offsets_;
        visit([&](uint32_t code,uint32_t ref,uint32_t pos_orientation) {
            occurrences_[next[slot(code)]++]={ref,pos_orientation};
        });
    }
    // Expected chance chains per contig base and reference strand that a
    // chain may still be explained by; 0 accepts every chain of min_seeds.
    void set_chance(double chance) {
        if (!(chance>=0) || !std::isfinite(chance)) throw std::invalid_argument("Non-negative finite chance level required");
        chance_=chance;
    }
    void set_padding(const std::unordered_map<std::string,int>& padding) {
        for (const auto& p:padding) if (p.second<0) throw std::invalid_argument("Negative marker padding");
        gene_padding_=padding;
    }
    Found search(const std::vector<std::string>& paths,int threads,
                 const std::vector<std::vector<std::string>>& genes) const {
        if (threads<1) throw std::invalid_argument("Positive thread count required");
        if (!genes.empty() && genes.size()!=paths.size()) throw std::invalid_argument("Per-input gene filter size mismatch");
        Found found; found.results.resize(paths.size());
        auto& results=found.results;
        std::atomic<size_t> room{0};
        {
            // The inputs expected to take longest first: by their size and,
            // when only some markers are looked for, the number of those.
            std::vector<size_t> order(paths.size()); std::vector<double> weight(paths.size(),0);
            for (size_t i=0;i<paths.size();++i) {
                order[i]=i;
                struct stat info;
                if (stat(paths[i].c_str(),&info)==0) weight[i]=double(info.st_size)*double(genes.empty() ? 1 : genes[i].size());
            }
            std::stable_sort(order.begin(),order.end(),[&](size_t a,size_t b) { return weight[a]>weight[b]; });
            // Reader and working memory of every thread: obtained by the
            // thread before any of them starts on the inputs, kept from
            // input to input, and returned by one thread after all have
            // finished. Returning it is a change of the address space too.
            struct Worker { Reader reader; Scratch scratch; };
            std::vector<std::unique_ptr<Worker>> workers;
            workers.resize(static_cast<size_t>(threads));
            #pragma omp parallel num_threads(threads)
            {
            Worker* worker=nullptr;
            try {
                workers[size_t(omp_get_thread_num())].reset(new Worker);
                worker=workers[size_t(omp_get_thread_num())].get();
                worker->scratch.room=&room;
                worker->reader.prepare(); worker->scratch.prepare(2*refs_.size());
            } catch (const std::bad_alloc&) {} // reported where it is needed
            #pragma omp barrier
            #pragma omp for schedule(dynamic,1)
            for (size_t turn=0;turn<paths.size();++turn) {
                const size_t i=order[turn];
                auto& out=results[i];
                if (!genes.empty() && genes[i].empty()) continue;
                if (!worker) { out.error="Out of memory"; continue; }
                Reader& reader=worker->reader; Scratch& scratch=worker->scratch;
                auto& allowed=scratch.allowed;
                allowed.clear(); scratch.some=false;
                try {
                    if (!genes.empty()) {
                        std::unordered_set<std::string> selected(genes[i].begin(),genes[i].end());
                        allowed.resize(refs_.size());
                        for (size_t r=0;r<refs_.size();++r) allowed[r]=selected.count(refs_[r].gene);
                        restrict(scratch);
                    }
                    if (!reader.open(paths[i])) throw std::runtime_error("Cannot open "+paths[i]);
                    scratch.windows.clear(); scratch.gene_anchors.assign(genes_.size(),0);
                    auto& names=scratch.names; auto& name=scratch.name; int status;
                    names.clear();
                    while ((status=reader.next())>=0) {
                        name.assign(reader.name());
                        if (!names.insert(name).second) throw std::runtime_error("Duplicate contig identifier: "+name);
                        contig(name,reader.sequence(),out,scratch);
                    }
                    if (status<-1 || names.empty()) throw std::runtime_error("Malformed or empty FASTA");
                    if (reader.failed()) throw std::runtime_error("Compressed input read error");
                    out.windows={scratch.text.keep(scratch.windows),scratch.windows.size()};
                    out.gene_anchors={scratch.text.keep(scratch.gene_anchors),scratch.gene_anchors.size()};
                } catch (const std::exception& e) {
                    out.error=e.what();
                }
                reader.close();
            }
            }
            for (auto& worker:workers) if (worker) worker->scratch.text.move_to(found.text);
            workers.clear();
        }
        for (size_t i=0;i<results.size();++i) if (!results[i].error.empty()) throw std::runtime_error(paths[i]+": "+results[i].error);
        return found;
    }
    // The scan for search windows, their DNA kept with the scan.
    Scan collect(const std::vector<std::string>& paths,int threads,
                 const std::vector<std::vector<std::string>>& genes={}) const { return Scan(search(paths,threads,genes),genes_); }
    // Markers in the order of their first reference; windows and hits name them by this index.
    const std::vector<std::string>& genes() const { return genes_; }
    IndexStats stats() const {
        IndexStats s; s.reference_sequences=refs_.size(); s.reference_occurrences=occurrences_.size();
        s.index_bytes=(offsets_.size()+rank_.size())*4+present_.size()*8+occurrences_.size()*sizeof(Occurrence);
        s.k=k_; s.span=seed_.span; s.band=band_; s.minimum_nonoverlapping_seeds=min_seeds_;
        s.chance_chains_per_base=chance_;
        s.reference_bases.assign(genes_.size(),0);
        for (size_t r=0;r<refs_.size();++r) s.reference_bases[gene_of_[r]]+=refs_[r].sequence.size();
        return s;
    }
};

}}  // namespace rabbit_tree::marker
