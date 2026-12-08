// DNA-only positional prefilter. Seeds create SEARCH WINDOWS, not homology calls.
// Every emitted window still requires the original nucleotide profile search.
#include <sys/stat.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/numpy.h>
#include <algorithm>
#include <cctype>
#include <cmath>
#include <chrono>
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
#include "profile_hmm.h"
namespace py = pybind11;

namespace {
using Clock = std::chrono::steady_clock;
double elapsed(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now()-start).count();
}
int base(unsigned char c) {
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
// A marker hit aligned to its profile during the scan. Coordinates are those
// of the contig as given; the envelope is counted from one and, on the
// reverse strand, from its larger end, as a profile search reports it. The
// two alignment strings hold one character per profile node of the hit.
struct Aligned {
    uint32_t gene; bool reverse; std::string_view contig; uint64_t start,end,length,envelope_from,envelope_to;
    int hmm_from,hmm_to; double evalue,score,bias; std::string_view aligned,confident;
};
struct Result {
    Span<Window> windows; Span<uint64_t> gene_anchors; Span<Aligned> hits;
    uint64_t bases=0,anchors=0,loci=0,cells=0,widened=0,searched=0; double seconds=0; std::string error;
};
struct Found { std::vector<Result> results; std::vector<std::unique_ptr<char[]>> text; };
using Region = std::tuple<std::string,uint64_t,uint64_t,uint64_t,bool>;

std::string project_columns(const std::string& aligned,const std::string& posterior,
        const std::string& rf,const std::string& original,size_t width,size_t start,size_t end,bool high_confidence) {
    if (aligned.size()!=posterior.size() || aligned.size()!=rf.size() || start>end || end>width)
        throw std::invalid_argument("Invalid profile coordinate/path dimensions");
    std::string answer(width,'-'); size_t residue=0,column=0;
    for (size_t j=0;j<aligned.size();++j) {
        bool match=rf[j]!='.'&&rf[j]!='-';
        bool present=aligned[j]!='.'&&aligned[j]!='-';
        if (match && column>=width) throw std::invalid_argument("Profile width mismatch");
        if (present) {
            auto c=char(std::toupper(static_cast<unsigned char>(aligned[j])));
            if (residue>=original.size() || c!=std::toupper(static_cast<unsigned char>(original[residue])))
                throw std::invalid_argument("Alignment does not reconstruct original DNA");
            if (match && (!high_confidence || (column>=start && column<end &&
                    (posterior[j]=='9'||posterior[j]=='*') && base(c)>=0))) answer[column]=c;
            ++residue;
        }
        column+=match;
    }
    if (residue!=original.size() || column!=width) throw std::invalid_argument("Incomplete profile path");
    return answer;
}

// The alignments nhmmer made of its own hits, read from a report written
// with --notextw. One entry per hit: target name, first and last aligned
// target base as printed (first > last on the reverse strand), first and
// last profile column, and two strings with one character per profile column
// from the first to the last: the aligned base in upper case ('-' where the
// column is deleted), and the same with every base removed that is not A, C,
// G or T with posterior code 9 or *. Insertions are not columns.
using SearchAlignment=std::tuple<std::string,long,long,long,long,std::string,std::string>;
std::vector<SearchAlignment> search_alignments(const std::string& path,const std::string& model) {
    std::vector<SearchAlignment> hits;
    std::string failure;
    {
        py::gil_scoped_release release;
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
            std::string aligned,confident; aligned.reserve(size_t(ht-hf+1)); confident.reserve(size_t(ht-hf+1));
            long residues=0;
            for (size_t j=0;j<consensus.size();++j) {
                const char c=bases[j];
                if (c!='-') ++residues;
                if (consensus[j]=='.') continue;
                const char upper=c=='-' ? '-' : char(std::toupper(static_cast<unsigned char>(c)));
                aligned.push_back(upper);
                confident.push_back(upper!='-' && (codes[j]=='9' || codes[j]=='*') && base(static_cast<unsigned char>(upper))>=0 ? upper : '-');
            }
            if (long(aligned.size())!=ht-hf+1 || residues!=std::labs(ae-af)+1) { failure="Alignment of "+target+" does not span its coordinates in "+path; break; }
            hits.emplace_back(target,af,ae,hf,ht,std::move(aligned),std::move(confident));
        }
        if (failure.empty() && !complete) failure="Incomplete search report "+path;
    }
    if (!failure.empty()) throw std::runtime_error(failure);
    return hits;
}

py::tuple pairwise_counts(const std::vector<std::string>& sequences,int threads) {
    if (sequences.empty() || sequences[0].empty() || sequences[0].size()>UINT32_MAX || threads<1)
        throw std::invalid_argument("Nonempty equal-length DNA and positive threads required");
    const size_t n=sequences.size(),width=sequences[0].size(),words=(width+63)/64;
    std::vector<uint64_t> planes(n*words*3,0);
    const std::string allowed="ACGTRYSWKMBDHVN-?.";
    for (size_t i=0;i<n;++i) {
        if (sequences[i].size()!=width) throw std::invalid_argument("Unequal DNA row lengths");
        for (size_t j=0;j<width;++j) {
            unsigned char c=std::toupper(static_cast<unsigned char>(sequences[i][j]));
            if (allowed.find(char(c))==std::string::npos) throw std::invalid_argument("Invalid DNA base");
            int b=base(c); if (b<0) continue;
            size_t at=i*words*3+j/64; uint64_t bit=1ULL<<(j%64);
            planes[at]|=bit;
            if (b&1) planes[at+words]|=bit;
            if (b&2) planes[at+2*words]|=bit;
        }
    }
    py::array_t<uint32_t> mismatch({n,n}),observed({n,n});
    auto* m=mismatch.mutable_data(); auto* v=observed.mutable_data();
    std::vector<std::pair<size_t,size_t>> tiles;
    constexpr size_t block=32;
    for (size_t i=0;i<n;i+=block) for (size_t j=0;j<=i;j+=block) tiles.emplace_back(i,j);
    {
        py::gil_scoped_release release;
        #pragma omp parallel for schedule(dynamic,1) num_threads(threads)
        for (size_t t=0;t<tiles.size();++t) {
            auto [bi,bj]=tiles[t];
            for (size_t i=bi;i<std::min(n,bi+block);++i) {
                const auto* a=planes.data()+i*words*3;
                for (size_t j=bj;j<std::min({n,bj+block,i+1});++j) {
                    const auto* b=planes.data()+j*words*3;
                    uint32_t matches=0,valid=0;
                    for (size_t k=0;k<words;++k) {
                        uint64_t shared=a[k]&b[k];
                        valid+=__builtin_popcountll(shared);
                        matches+=__builtin_popcountll(((a[k+words]^b[k+words])|(a[k+2*words]^b[k+2*words]))&shared);
                    }
                    m[i*n+j]=m[j*n+i]=matches; v[i*n+j]=v[j*n+i]=valid;
                }
            }
        }
    }
    return py::make_tuple(mismatch,observed);
}

std::vector<std::vector<std::string>> extract_regions(const std::vector<std::string>& paths,
        const std::vector<std::vector<Region>>& regions,int threads) {
    if (paths.size()!=regions.size() || threads<1) throw std::invalid_argument("Invalid extraction batch");
    std::vector<std::vector<std::string>> result(paths.size());
    std::vector<std::string> errors(paths.size());
    {
        py::gil_scoped_release release;
        #pragma omp parallel num_threads(threads)
        {
        Reader reader;
        #pragma omp for schedule(dynamic,1)
        for (size_t i=0;i<paths.size();++i) {
            if (regions[i].empty()) continue;
            if (!reader.open(paths[i])) { errors[i]="Cannot open input"; continue; }
            result[i].resize(regions[i].size());
            try {
                int status;
                while ((status=reader.next())>=0) {
                    const std::string_view name=reader.name(),bases=reader.sequence();
                    for (size_t j=0;j<regions[i].size();++j) {
                        const auto& r=regions[i][j];
                        if (std::get<0>(r)!=name) continue;
                        uint64_t a=std::get<1>(r),b=std::get<2>(r);
                        if (a>=b || b>bases.size() || std::get<3>(r)!=bases.size() || !result[i][j].empty())
                            throw std::runtime_error("Original coordinate/length/contig mismatch");
                        std::string s(bases.substr(a,b-a));
                        const std::string from="ACGTRYMKSWBDHVN",to="TGCAYRKMSWVHDBN";
                        for (auto& c:s) {
                            c=char(std::toupper(static_cast<unsigned char>(c)));
                            auto at=from.find(c);
                            if (at==std::string::npos) throw std::runtime_error("Non-DNA input base");
                            if (std::get<4>(r)) c=to[at];
                        }
                        if (std::get<4>(r)) std::reverse(s.begin(),s.end());
                        result[i][j]=std::move(s);
                    }
                }
                if (status<-1) throw std::runtime_error("Malformed FASTA");
                for (const auto& s:result[i]) if (s.empty()) throw std::runtime_error("Requested contig not found");
            } catch (const std::exception& e) { errors[i]=e.what(); }
            reader.close();
        }
        }
    }
    for (size_t i=0;i<paths.size();++i) if (!errors[i].empty()) throw std::runtime_error(paths[i]+": "+errors[i]);
    return result;
}

// Search windows of one scan, kept outside Python: the caller sees their
// coordinates and sizes, asks which windows repeat an earlier one, and has
// FASTA batches written straight from here.
// Distributes the contigs of each FASTA over at most outputs.size() files of
// similar size, whole contigs only: longest first, each to the lightest
// file so far. Returns the bases written to every file; a file that would
// stay empty is not created. Existing files are never overwritten.
std::vector<std::vector<uint64_t>> split_contigs(
        const std::vector<std::pair<std::string,std::vector<std::string>>>& jobs,int threads) {
    if (threads<1) throw std::invalid_argument("Positive thread count required");
    for (const auto& job:jobs) if (job.second.empty()) throw std::invalid_argument("At least one output per input required");
    std::vector<std::vector<uint64_t>> sizes(jobs.size());
    std::vector<std::string> errors(jobs.size());
    {
        py::gil_scoped_release release;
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

py::dict anchors_by_gene(const Result& r,const std::vector<std::string>& genes) {
    py::dict d;
    for (size_t g=0;g<r.gene_anchors.size();++g) if (r.gene_anchors[g]) d[py::str(genes[g])]=r.gene_anchors[g];
    return d;
}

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
    // Per input, as Index.scan reports it, with (size, id) in place of the sequence.
    py::list reports() const {
        py::list response; uint64_t id=0;
        for (const auto& r:results_) {
            py::list windows;
            for (const auto& w:r.windows) windows.append(py::make_tuple(genes_[w.gene],w.contig,w.start,w.end,w.length,w.sequence.size(),id++));
            py::dict d; d["windows"]=windows; d["bases"]=r.bases; d["anchors"]=r.anchors; d["seconds"]=r.seconds;
            d["gene_anchors"]=anchors_by_gene(r,genes_);
            response.append(d);
        }
        return response;
    }
    // For every window, the first window (in id order) with the same marker
    // and exactly the same DNA; a window that repeats none maps to itself.
    std::vector<uint64_t> first_identical(int threads) const {
        if (threads<1) throw std::invalid_argument("Positive thread count required");
        const size_t n=where_.size();
        std::vector<uint64_t> digest(n),first(n);
        {
            py::gil_scoped_release release;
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
    // One FASTA file per batch: (path, window ids, record names). Existing
    // files are never overwritten.
    void write(const std::vector<std::tuple<std::string,std::vector<uint64_t>,std::vector<std::string>>>& batches,int threads) const {
        if (threads<1) throw std::invalid_argument("Positive thread count required");
        for (const auto& batch:batches) {
            if (std::get<1>(batch).size()!=std::get<2>(batch).size()) throw std::invalid_argument("One name per window required");
            for (uint64_t id:std::get<1>(batch)) window(id);
        }
        std::vector<std::string> errors(batches.size());
        {
            py::gil_scoped_release release;
            #pragma omp parallel for schedule(dynamic,1) num_threads(threads)
            for (size_t b=0;b<batches.size();++b) {
                const auto& path=std::get<0>(batches[b]);
                FILE* file=std::fopen(path.c_str(),"wx");
                if (!file) { errors[b]="Cannot create "+path; continue; }
                bool good=true;
                for (size_t j=0;j<std::get<1>(batches[b]).size() && good;++j) {
                    const std::string& name=std::get<2>(batches[b])[j]; const std::string_view bases=window(std::get<1>(batches[b])[j]).sequence;
                    good=std::fputc('>',file)!=EOF && std::fwrite(name.data(),1,name.size(),file)==name.size() && std::fputc('\n',file)!=EOF
                        && std::fwrite(bases.data(),1,bases.size(),file)==bases.size() && std::fputc('\n',file)!=EOF;
                }
                if (std::fclose(file)!=0 || !good) errors[b]="Cannot write "+path;
            }
        }
        for (const auto& error:errors) if (!error.empty()) throw std::runtime_error(error);
    }
    // Drops the window DNA; coordinates and sizes were already reported.
    void release() {
        results_.clear(); results_.shrink_to_fit(); text_.clear(); text_.shrink_to_fit();
        where_.clear(); where_.shrink_to_fit();
    }
};

class Index {
    int k_,band_,min_seeds_,padding_; size_t longest_=0; // longest reference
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
        // Of a scan that aligns what it finds.
        struct Pooled { uint32_t key; int32_t k; int64_t diagonal,t; };
        struct Local { uint32_t key; rabbit_tree::profile::Hit hit; bool dropped; };
        // A locus proposed for alignment: its chained seeds are `count`
        // points from `first` on, and `contig` the held contig it lies in.
        struct Proposed { uint32_t key; int score; uint32_t contig,first,count; };
        std::vector<Proposed> proposed,queued,chosen; std::vector<rabbit_tree::profile::Anchor> chains,queued_chains;
        std::vector<std::string> held,held_names; size_t holding=0;
        std::vector<std::vector<int>> leading; // best chain scores per marker so far, descending
        std::vector<Pooled> pooled; std::vector<std::pair<size_t,size_t>> loci;
        std::vector<rabbit_tree::profile::Anchor> points,chained; std::vector<int> chain_score,chain_back;
        std::vector<rabbit_tree::profile::Hit> found; std::vector<Local> local; std::vector<Aligned> hits;
        rabbit_tree::profile::Aligner aligner;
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
                Scratch& scratch, bool align) const {
        const uint64_t* const present=scratch.some ? scratch.some_present.data() : present_.data();
        const uint32_t* const rank=scratch.some ? scratch.some_rank.data() : rank_.data();
        const uint32_t* const offsets=scratch.some ? scratch.some_offsets.data() : offsets_.data();
        const Occurrence* const occurrences=scratch.some ? scratch.some_occurrences.data() : occurrences_.data();
        if (sequence.size()>uint64_t(std::numeric_limits<int32_t>::max()))
            throw std::runtime_error("Contig exceeds supported 2^31-1 bases");
        // An anchor is (diagonal, contig position) packed into one word, the
        // diagonal shifted by the reference length to be non-negative, and
        // the reference strand it belongs to.
        // A scan that aligns what it finds goes through a long contig in
        // overlapping pieces: the anchors of a piece stay in cache, and no
        // locus is longer than the overlap. (The windows of the other scan
        // are those of the whole contig, as they have always been.)
        const size_t overlap=size_t(2)*longest_+size_t(band_)+size_t(seed_.span)+1024,stride=size_t(1)<<18;
        const bool pieces=align && sequence.size()>stride+overlap;
        std::vector<Interval>& candidates=scratch.candidates;
        candidates.clear(); scratch.pooled.clear();
        const std::string_view whole=sequence;
        for (size_t offset=0;offset<whole.size();offset+=stride) {
        if (pieces) sequence=whole.substr(offset,stride+overlap);
        else if (offset) break;
        const uint32_t origin=uint32_t(pieces ? offset : 0);
        scratch.anchors=0;
        kmers(sequence,seed_,[&](uint32_t code,uint32_t local,bool orientation,bool palindrome) {
            const uint32_t pos=origin+local;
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
        out.anchors+=anchors; if (!offset) out.bases+=whole.size();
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
          size_t pooled_until=0; // anchors of this strand already handed to the alignment
          const size_t found=first_of[strand+1]-first_of[strand];
          if (!found) continue;
          uint64_t* const strand_keys=sorted+first_of[strand];
          const uint32_t ref_index=uint32_t(strand/2);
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
          gene_anchors[gene_of_[ref_index]]+=hits.size();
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
                    if (a<b && !align) candidates.push_back({gene_of_[ref_index],a,b});
                    if (align) {
                        // The seeds of an accepted chain, as points of the
                        // profile: the node of the reference base a seed
                        // starts at, and the base of the scanned strand
                        // aligned to it.
                        const bool reverse=strand&1;
                        const int32_t* node=node_of_.data()+node_first_[ref_index];
                        for (size_t t=std::max(first,pooled_until);t<last;++t) {
                            const int64_t rpos=int64_t(hits[t].qpos)-hits[t].diagonal;
                            const int64_t original=reverse ? shift-seed_.span-rpos : rpos;
                            const int64_t at=reverse ? int64_t(whole.size())-hits[t].qpos-seed_.span : hits[t].qpos;
                            const int32_t k=node[original];
                            scratch.pooled.push_back({2*gene_of_[ref_index]+uint32_t(reverse),k,at-k,at});
                        }
                        pooled_until=last;
                    }
                }
            }
            // Overlapping diagonal bands avoid a hard bin-boundary blind spot.
            size_t next=first+1;
            while (next<last && hits[next].diagonal==hits[first].diagonal) ++next;
            first=next;
          }
        }
        if (pieces && offset+stride+overlap>=whole.size()) break;
        }
        sequence=whole;
        if (align) {
            propose(scratch);
            if (budget_>0) hold(name,sequence,scratch);
            else align_proposed(name,sequence,scratch.proposed.data(),scratch.proposed.size(),scratch.chains.data(),out,scratch);
            return;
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
    // The loci of the contig just scanned. The seeds of a marker and strand
    // that lie on nearby diagonals are one locus, whichever reference they
    // come from; its seeds are chained to advance in target and profile.
    void propose(Scratch& scratch) const {
        using namespace rabbit_tree::profile;
        auto& pooled=scratch.pooled;
        scratch.proposed.clear(); scratch.chains.clear();
        if (pooled.empty()) return;
        std::sort(pooled.begin(),pooled.end(),[](const Scratch::Pooled& a,const Scratch::Pooled& b) {
            return a.key!=b.key ? a.key<b.key : a.diagonal!=b.diagonal ? a.diagonal<b.diagonal : a.t<b.t; });
        auto& loci=scratch.loci; loci.clear();
        for (size_t a=0;a<pooled.size();) {
            size_t b=a+1; const int64_t gap=std::max(128,models_[pooled[a].key>>1].M/4);
            while (b<pooled.size() && pooled[b].key==pooled[a].key && pooled[b].diagonal-pooled[b-1].diagonal<=gap) ++b;
            loci.emplace_back(a,b); a=b;
        }
        // The locus with most seeds first: what it aligns need not be aligned again.
        std::stable_sort(loci.begin(),loci.end(),[&](const auto& a,const auto& b) {
            return pooled[a.first].key!=pooled[b.first].key ? pooled[a.first].key<pooled[b.first].key : a.second-a.first>b.second-b.first; });
        for (const auto& locus:loci) {
            auto& points=scratch.points; points.clear();
            for (size_t t=locus.first;t<locus.second;++t) points.push_back({pooled[t].t,int(pooled[t].k)});
            const int score=chain(points,seed_.span,scratch.chained,scratch.chain_score,scratch.chain_back);
            if (scratch.chained.empty()) continue;
            scratch.proposed.push_back({pooled[locus.first].key,score,0,uint32_t(scratch.chains.size()),uint32_t(scratch.chained.size())});
            scratch.chains.insert(scratch.chains.end(),scratch.chained.begin(),scratch.chained.end());
        }
    }
    // With a budget, the loci of a marker compete across the contigs of an
    // input: those that can still be among its best chains are kept, with
    // their contig, until the input has been read.
    void hold(const std::string& name,std::string_view sequence,Scratch& scratch) const {
        bool kept=false;
        for (const auto& item:scratch.proposed) {
            auto& leading=scratch.leading[item.key>>1];
            if (leading.size()==size_t(budget_) && item.score<=leading.back()) continue;
            leading.insert(std::upper_bound(leading.begin(),leading.end(),item.score,std::greater<int>()),item.score);
            if (leading.size()>size_t(budget_)) leading.pop_back();
            auto copy=item; copy.contig=uint32_t(scratch.holding); copy.first=uint32_t(scratch.queued_chains.size());
            scratch.queued.push_back(copy);
            scratch.queued_chains.insert(scratch.queued_chains.end(),scratch.chains.begin()+item.first,scratch.chains.begin()+item.first+item.count);
            kept=true;
        }
        if (!kept) return;
        if (scratch.holding==scratch.held.size()) { scratch.held.emplace_back(); scratch.held_names.emplace_back(); }
        scratch.held[scratch.holding].assign(sequence.data(),sequence.size());
        scratch.held_names[scratch.holding++].assign(name);
    }
    // Aligns the best loci of every marker once the input has been read.
    void settle(Result& out,Scratch& scratch) const {
        auto& queued=scratch.queued;
        std::stable_sort(queued.begin(),queued.end(),[](const Scratch::Proposed& a,const Scratch::Proposed& b) {
            return (a.key>>1)!=(b.key>>1) ? (a.key>>1)<(b.key>>1) : a.score>b.score; });
        auto& chosen=scratch.chosen; chosen.clear();
        for (size_t i=0,rank=0;i<queued.size();++i) {
            rank=i && (queued[i].key>>1)==(queued[i-1].key>>1) ? rank+1 : 0;
            if (rank<size_t(budget_)) chosen.push_back(queued[i]);
        }
        // By contig; within it by marker and strand, the best chain first.
        std::stable_sort(chosen.begin(),chosen.end(),[](const Scratch::Proposed& a,const Scratch::Proposed& b) {
            return a.contig!=b.contig ? a.contig<b.contig : a.key<b.key; });
        for (size_t i=0;i<chosen.size();) {
            size_t j=i; while (j<chosen.size() && chosen[j].contig==chosen[i].contig) ++j;
            align_proposed(scratch.held_names[chosen[i].contig],scratch.held[chosen[i].contig],chosen.data()+i,j-i,scratch.queued_chains.data(),out,scratch);
            i=j;
        }
        queued.clear(); scratch.queued_chains.clear(); scratch.holding=0;
        for (auto& leading:scratch.leading) leading.clear();
    }
    // Aligns loci of one contig to their profiles.
    void align_proposed(const std::string& name,std::string_view sequence,const Scratch::Proposed* items,size_t count,
                        const rabbit_tree::profile::Anchor* chains,Result& out,Scratch& scratch) const {
        using namespace rabbit_tree::profile;
        if (!count) return;
        auto& local=scratch.local; local.clear();
        const size_t cells=scratch.aligner.cells; const int widened=scratch.aligner.repeats,searched=scratch.aligner.searched;
        for (size_t c=0;c<count;++c) {
            const uint32_t key=items[c].key;
            scratch.chained.assign(chains+items[c].first,chains+items[c].first+items[c].count);
            size_t covered=0;
            for (const auto& a:scratch.chained)
                for (const auto& other:local)
                    if (other.key==key && a.t>=other.hit.env_from && a.t<other.hit.env_to) { ++covered; break; }
            if (5*covered>=4*scratch.chained.size()) continue;
            ++out.loci;
            scratch.found.clear();
            const Target target{sequence.data(),int64_t(sequence.size()),bool(key&1)};
            scratch.aligner.locate(models_[key>>1],target,scratch.chained,options_,scratch.found);
            for (auto& hit:scratch.found) local.push_back({key,std::move(hit),false});
        }
        out.cells+=scratch.aligner.cells-cells; out.widened+=uint64_t(scratch.aligner.repeats-widened);
        out.searched+=uint64_t(scratch.aligner.searched-searched);
        // Two alignments of the same stretch: the better one stays, by the
        // rule of the profile search (same strand, shared profile columns,
        // and an end in common or one nearly within the other).
        std::sort(local.begin(),local.end(),[](const Scratch::Local& a,const Scratch::Local& b) {
            return a.key!=b.key ? a.key<b.key : a.hit.from!=b.hit.from ? a.hit.from<b.hit.from : a.hit.to<b.hit.to; });
        for (size_t i=1,j=0;i<local.size();++i) {
            const Hit &a=local[j].hit,&b=local[i].hit;
            const int64_t shared=std::min(a.to,b.to)-std::max(a.from,b.from);
            if (local[i].key==local[j].key && std::min(a.hmm_to,b.hmm_to)>=std::max(a.hmm_from,b.hmm_from) &&
                    (std::llabs(a.from-b.from)<=3 || std::llabs(a.to-b.to)<=3 ||
                     double(shared)>=.95*double(b.to-b.from) || double(shared)>=.95*double(a.to-a.from))) {
                const size_t drop=b.lnp<a.lnp ? j : i;
                local[drop].dropped=true;
                if (drop==j) j=i;
            } else j=i;
        }
        std::string_view kept_name;
        const uint64_t length=sequence.size();
        for (const auto& item:local) {
            if (item.dropped) continue;
            const Hit& h=item.hit; const bool reverse=item.key&1;
            if (kept_name.data()==nullptr) kept_name=scratch.text.keep(name);
            Aligned a;
            a.gene=item.key>>1; a.reverse=reverse; a.contig=kept_name; a.length=length;
            a.start=uint64_t(reverse ? int64_t(length)-h.to : h.from); a.end=uint64_t(reverse ? int64_t(length)-h.from : h.to);
            a.envelope_from=uint64_t(reverse ? int64_t(length)-h.env_from : h.env_from+1);
            a.envelope_to=uint64_t(reverse ? int64_t(length)-h.env_to+1 : h.env_to);
            a.hmm_from=h.hmm_from; a.hmm_to=h.hmm_to; a.evalue=h.evalue; a.score=h.score; a.bias=h.bias;
            a.aligned=scratch.text.keep(std::string_view(h.aligned)); a.confident=scratch.text.keep(std::string_view(h.confident));
            scratch.hits.push_back(a);
        }
    }
    std::vector<rabbit_tree::profile::Model> models_;   // by marker
    std::vector<uint32_t> node_first_; std::vector<int32_t> node_of_; // profile node of every reference base
    rabbit_tree::profile::Options options_;
    int budget_=0;
public:
    // Profiles of the markers and the alignments they were built from:
    // <library>/profiles/<marker>.hmm and <library>/alignments/<marker>.afa.
    // Every reference must be a row of the alignment of its marker.
    void attach(const std::string& library) {
        std::vector<rabbit_tree::profile::Model> models;
        std::vector<uint32_t> node_first(refs_.size(),0); std::vector<int32_t> node_of;
        std::vector<uint8_t> placed(refs_.size(),0);
        for (uint32_t g=0;g<genes_.size();++g) {
            models.push_back(rabbit_tree::profile::Model::read(library+"/profiles/"+genes_[g]+".hmm"));
            const auto& model=models.back();
            const std::string path=library+"/alignments/"+genes_[g]+".afa";
            Reader reader;
            if (!reader.open(path)) throw std::runtime_error("Cannot open "+path);
            int status;
            while ((status=reader.next())>=0) {
                const std::string_view row=reader.sequence();
                std::string bases; bases.reserve(row.size());
                for (char c:row) { const int b=base(static_cast<unsigned char>(c)); if (b>=0) bases.push_back("ACGT"[b]); else if (c!='-' && c!='.') bases.push_back('N'); }
                for (uint32_t r=0;r<refs_.size();++r) {
                    if (gene_of_[r]!=g || placed[r] || refs_[r].sequence!=bases) continue;
                    placed[r]=1; node_first[r]=uint32_t(node_of.size());
                    int k=1;
                    for (size_t c=0;c<row.size();++c) {
                        while (k<model.M && model.column[k+1]<=int(c)+1) ++k;
                        if (row[c]!='-' && row[c]!='.') node_of.push_back(k);
                    }
                }
            }
            reader.close();
            if (status<-1) throw std::runtime_error("Malformed alignment "+path);
        }
        for (uint32_t r=0;r<refs_.size();++r) if (!placed[r]) throw std::runtime_error("Reference of "+refs_[r].gene+" is not a row of its profile alignment");
        models_=std::move(models); node_first_=std::move(node_first); node_of_=std::move(node_of);
    }
    // Band of the alignment: half-width at a seed, bases per further unit
    // of width away from a seed, and how close to the band edge an
    // alignment may run before it is repeated in a wider band.
    // Most loci of a marker aligned per input, the best seed chains first;
    // 0 aligns every locus.
    void set_budget(int budget) {
        if (budget<0) throw std::invalid_argument("Non-negative locus budget required");
        budget_=budget;
    }
    void set_band(int width,int spread,int edge,bool join,float within) {
        if (width<1 || spread<1 || edge<0 || !(within>=0.f && within<1.f)) throw std::invalid_argument("Positive band width and spread required");
        options_.width=width; options_.spread=spread; options_.edge=edge; options_.join=join; options_.within=within;
    }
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
            lengths_.push_back(uint32_t(seq.size())); longest_=std::max(longest_,seq.size());
            refs_.push_back({pair.first,std::move(seq)});
        }
        // (code, occurrence) in reference order, then grouped by code.
        std::vector<std::pair<uint32_t,Occurrence>> listed;
        for (uint32_t r=0;r<refs_.size();++r)
            kmers(refs_[r].sequence,seed_,[&](uint32_t code,uint32_t pos,bool reverse,bool) {
                listed.push_back({code,{r,(pos<<1)|uint32_t(reverse)}});
            });
        if (listed.size()>UINT32_MAX) throw std::overflow_error("Too many reference seeds");
        std::stable_sort(listed.begin(),listed.end(),[](const auto& a,const auto& b) { return a.first<b.first; });
        present_.assign((codes+63)/64,0);
        occurrences_.reserve(listed.size());
        for (size_t i=0;i<listed.size();++i) {
            if (i==0 || listed[i].first!=listed[i-1].first) {
                present_[listed[i].first>>6]|=1ULL<<(listed[i].first&63);
                offsets_.push_back(uint32_t(i));
            }
            occurrences_.push_back(listed[i].second);
        }
        offsets_.push_back(uint32_t(listed.size()));
        rank_.resize(present_.size());
        uint32_t before=0;
        for (size_t w=0;w<present_.size();++w) { rank_[w]=before; before+=uint32_t(__builtin_popcountll(present_[w])); }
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
                 const std::vector<std::vector<std::string>>& genes,bool align=false) const {
        if (threads<1) throw std::invalid_argument("Positive thread count required");
        if (align && models_.empty()) throw std::logic_error("No profiles attached");
        if (!genes.empty() && genes.size()!=paths.size()) throw std::invalid_argument("Per-input gene filter size mismatch");
        Found found; found.results.resize(paths.size());
        auto& results=found.results;
        std::atomic<size_t> room{0};
        {
            py::gil_scoped_release release;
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
                auto begin=Clock::now(); auto& out=results[i];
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
                    scratch.windows.clear(); scratch.hits.clear(); scratch.gene_anchors.assign(genes_.size(),0);
                    scratch.queued.clear(); scratch.queued_chains.clear(); scratch.holding=0;
                    scratch.leading.resize(genes_.size());
                    for (auto& leading:scratch.leading) leading.clear();
                    auto& names=scratch.names; auto& name=scratch.name; int status;
                    names.clear();
                    while ((status=reader.next())>=0) {
                        name.assign(reader.name());
                        if (!names.insert(name).second) throw std::runtime_error("Duplicate contig identifier: "+name);
                        contig(name,reader.sequence(),out,scratch,align);
                    }
                    if (status<-1 || names.empty()) throw std::runtime_error("Malformed or empty FASTA");
                    if (reader.failed()) throw std::runtime_error("Compressed input read error");
                    if (align && budget_>0) settle(out,scratch);
                    out.windows={scratch.text.keep(scratch.windows),scratch.windows.size()};
                    out.hits={scratch.text.keep(scratch.hits),scratch.hits.size()};
                    out.gene_anchors={scratch.text.keep(scratch.gene_anchors),scratch.gene_anchors.size()};
                } catch (const std::exception& e) {
                    out.error=e.what();
                }
                reader.close(); out.seconds=elapsed(begin);
            }
            }
            for (auto& worker:workers) if (worker) worker->scratch.text.move_to(found.text);
            workers.clear();
        }
        for (size_t i=0;i<results.size();++i) if (!results[i].error.empty()) throw std::runtime_error(paths[i]+": "+results[i].error);
        return found;
    }
    py::list scan(const std::vector<std::string>& paths,int threads,
                 const std::vector<std::vector<std::string>>& genes) const {
        auto found=search(paths,threads,genes);
        auto& results=found.results;
        py::list response;
        for (size_t i=0;i<results.size();++i) {
            auto& r=results[i];
            py::list windows;
            for (auto& w:r.windows) windows.append(py::make_tuple(genes_[w.gene],w.contig,w.start,w.end,w.length,w.sequence));
            py::dict d; d["windows"]=windows; d["bases"]=r.bases; d["anchors"]=r.anchors; d["seconds"]=r.seconds;
            d["gene_anchors"]=anchors_by_gene(r,genes_);
            response.append(d);
        }
        return response;
    }
    // Scans and aligns: every candidate locus goes to the profile of its
    // marker while its contig is still at hand, in the thread that found
    // it. Per input, the hits as (marker, contig, start, end, reverse,
    // first node, last node, E-value, score, bias, envelope from, envelope
    // to, contig length, aligned, confident).
    py::list align(const std::vector<std::string>& paths,int threads,
                   const std::vector<std::vector<std::string>>& genes) const {
        auto found=search(paths,threads,genes,true);
        py::list response;
        for (auto& r:found.results) {
            py::list hits;
            for (const auto& h:r.hits) hits.append(py::make_tuple(genes_[h.gene],h.contig,h.start,h.end,h.reverse,h.hmm_from,h.hmm_to,
                h.evalue,h.score,h.bias,h.envelope_from,h.envelope_to,h.length,h.aligned,h.confident));
            py::dict d; d["hits"]=hits; d["bases"]=r.bases; d["anchors"]=r.anchors; d["seconds"]=r.seconds;
            d["loci"]=r.loci; d["cells"]=r.cells; d["widened"]=r.widened; d["searched"]=r.searched;
            d["gene_anchors"]=anchors_by_gene(r,genes_);
            response.append(d);
        }
        return response;
    }
    // The same scan with the window DNA kept on the native side.
    Scan collect(const std::vector<std::string>& paths,int threads,
                 const std::vector<std::vector<std::string>>& genes) const { return Scan(search(paths,threads,genes),genes_); }
    py::dict stats() const {
        py::dict d; d["reference_sequences"]=refs_.size(); d["reference_occurrences"]=occurrences_.size();
        d["index_bytes"]=(offsets_.size()+rank_.size())*4+present_.size()*8+occurrences_.size()*sizeof(Occurrence);
        d["k"]=k_; d["span"]=seed_.span; d["band"]=band_; d["minimum_nonoverlapping_seeds"]=min_seeds_;
        d["chance_chains_per_base"]=chance_;
        // Reference bases per marker: with the anchors of a scan they give
        // the rate at which an assembly shares seeds with a marker.
        py::dict bases;
        std::vector<uint64_t> total(genes_.size());
        for (size_t r=0;r<refs_.size();++r) total[gene_of_[r]]+=refs_[r].sequence.size();
        for (size_t g=0;g<genes_.size();++g) bases[py::str(genes_[g])]=total[g];
        d["reference_bases"]=bases; return d;
    }
};

// A profile on its own, with every cell of the matrix computed: the
// reference the banded alignment of a scan is compared with.
class Profile {
    rabbit_tree::profile::Model model_;
    static py::dict report(const rabbit_tree::profile::Hit& h) {
        py::dict d; d["from"]=h.from; d["to"]=h.to; d["env_from"]=h.env_from; d["env_to"]=h.env_to;
        d["hmm_from"]=h.hmm_from; d["hmm_to"]=h.hmm_to; d["score"]=h.score; d["bias"]=h.bias; d["evalue"]=h.evalue;
        d["aligned"]=h.aligned; d["confident"]=h.confident; return d;
    }
public:
    explicit Profile(const std::string& path) : model_(rabbit_tree::profile::Model::read(path)) {}
    int width() const { return model_.M; }
    int longest() const { return model_.maxl; }
    // Regions of one strand of `sequence` in which the profile is occupied:
    // (first base, end), counted along the strand.
    std::vector<std::pair<int64_t,int64_t>> regions(const std::string& sequence,bool reverse) const {
        using namespace rabbit_tree::profile;
        Aligner aligner; Target target{sequence.data(),int64_t(sequence.size()),reverse};
        Band band; band.full(0,int(sequence.size()),model_.M);
        return aligner.occupied(model_,target,band);
    }
    // The hit within bases from..to of one strand, or None.
    py::object rescore(const std::string& sequence,bool reverse,long from,long to,bool trim) const {
        using namespace rabbit_tree::profile;
        Aligner aligner; Target target{sequence.data(),int64_t(sequence.size()),reverse};
        Band band; band.full(0,int(sequence.size()),model_.M);
        Hit hit; double check=0;
        if (!aligner.rescore(model_,target,band,from,to,Options(),hit,&check,nullptr,trim)) return py::none();
        py::dict d=report(hit); d["check"]=check; return std::move(d);
    }
};
}
PYBIND11_MODULE(_marker_seed,m) {
    py::class_<Profile>(m,"Profile").def(py::init<const std::string&>())
        .def_property_readonly("width",&Profile::width).def_property_readonly("longest",&Profile::longest)
        .def("regions",&Profile::regions)
        .def("rescore",&Profile::rescore,py::arg("sequence"),py::arg("reverse"),py::arg("start"),py::arg("end"),py::arg("trim")=false);
    m.def("project_columns",&project_columns,py::arg("aligned"),py::arg("posterior"),py::arg("rf"),
        py::arg("original"),py::arg("width"),py::arg("start"),py::arg("end"),py::arg("high_confidence")=true);
    m.def("pairwise_counts",&pairwise_counts,py::arg("sequences"),py::arg("threads")=1);
    m.def("search_alignments",&search_alignments,py::arg("path"),py::arg("model"));
    m.def("extract_regions",&extract_regions,py::arg("paths"),py::arg("regions"),py::arg("threads")=1);
    m.def("split_contigs",&split_contigs,py::arg("jobs"),py::arg("threads")=1);
    py::class_<Scan>(m,"Scan")
        .def("reports",&Scan::reports).def("first_identical",&Scan::first_identical,py::arg("threads")=1)
        .def("write",&Scan::write,py::arg("batches"),py::arg("threads")=1).def("release",&Scan::release);
    py::class_<Index>(m,"Index")
        .def(py::init<const std::vector<std::pair<std::string,std::string>>&,int,int,int,int,const std::string&>(),
            py::arg("references"),py::arg("k")=12,py::arg("band")=64,py::arg("min_seeds")=3,py::arg("padding")=128,
            py::arg("pattern")="")
        .def("scan",&Index::scan,py::arg("paths"),py::arg("threads")=1,
             py::arg("genes")=std::vector<std::vector<std::string>>{}).def("stats",&Index::stats)
        .def("set_chance",&Index::set_chance)
        .def("collect",&Index::collect,py::arg("paths"),py::arg("threads")=1,
             py::arg("genes")=std::vector<std::vector<std::string>>{})
        .def("set_padding",&Index::set_padding).def("attach",&Index::attach).def("set_band",&Index::set_band).def("set_budget",&Index::set_budget)
        .def("align",&Index::align,py::arg("paths"),py::arg("threads")=1,
             py::arg("genes")=std::vector<std::vector<std::string>>{});
}
