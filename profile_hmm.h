// Nucleotide profile HMM alignment restricted to a band of the dynamic
// programming matrix.
//
// A marker locus is found by exact seeds shared with the reference sequences
// of the marker. Those seeds also say where the locus lies in the profile:
// every reference base is a column of the profile, so a seed is a point of
// the alignment path, and the path between two seeds stays close to the
// diagonals they lie on. Forward, Backward, posterior decoding and the
// optimal-accuracy alignment are computed for the cells near that path only,
// and the cost of a locus falls from (profile columns x window bases) to
// (band width x locus bases).
//
// Model, scores and alignment follow HMMER 3.4 as nhmmer applies it to long
// DNA targets (p7_ProfileConfig, p7_domaindef.c, p7_pipeline.c): local
// entry by match occupancy, free exits, insert emissions equal to the
// background; regions from a multihit pass, each rescored on its own as one
// hit in an envelope of the alignment and 20 bases on either side, with the
// background shifted towards the composition of that envelope; the bit score
// referred to a window of the profile's maximum hit length, and the E-value
// from the Forward score distribution stored with the profile.
#ifndef RABBIT_TREE_PROFILE_HMM_H
#define RABBIT_TREE_PROFILE_HMM_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <sys/mman.h>
#if defined(__SSE__)
#include <xmmintrin.h>
#endif

namespace rabbit_tree {
namespace profile {

// Transition and emission arrays are indexed by node 0..M+1: node 0 and node
// M+1 do not exist and hold zeros, so that a row of the matrix may read one
// node past either end of its band.
struct Model {
    std::string name;
    int M=0,maxl=0;
    double tau=0,lambda=0;
    std::vector<float> tmm,tmi,tmd,tim,tii,tdm,tdd; // out of node k
    // Deletions run along a row, each from the one before. Within four
    // nodes k0..k0+3 (k0 a multiple of four) they are computed from the
    // deletion that enters the four, times these products of tdd: `ahead`
    // from node k0-1 to k-1, `behind` from node k to k0+3.
    std::vector<float> ahead,behind;
    std::vector<float> tbm;                         // local entry into match k
    std::vector<float> match[4];                    // emission probabilities
    std::vector<float> odds[5];                     // against the uniform background; [4] an unknown base
    std::vector<int> column;                        // node -> column of the alignment the profile was built from (1-based)

    static Model read(const std::string& path) {
        std::ifstream in(path);
        if (!in) throw std::runtime_error("Cannot open profile "+path);
        Model m; std::string line; bool dna=false,stats=false;
        auto fail=[&](const char* what) { return std::runtime_error(std::string(what)+" in profile "+path); };
        while (std::getline(in,line)) {
            std::istringstream row(line); std::string key; row>>key;
            if (key=="NAME") row>>m.name;
            else if (key=="LENG") row>>m.M;
            else if (key=="MAXL") row>>m.maxl;
            else if (key=="ALPH") { std::string a; row>>a; dna=a=="DNA"; }
            else if (key=="STATS") {
                std::string scope,kind; row>>scope>>kind;
                if (scope=="LOCAL" && kind=="FORWARD") { row>>m.tau>>m.lambda; stats=bool(row); }
            } else if (key=="HMM") break;
        }
        if (!dna || m.M<1 || m.maxl<1 || !stats || m.name.empty() || !(m.lambda>0)) throw fail("Missing DNA header fields");
        const size_t n=size_t(m.M)+2;
        for (auto* t:{&m.tmm,&m.tmi,&m.tmd,&m.tim,&m.tii,&m.tdm,&m.tdd,&m.tbm}) t->assign(n,0.f);
        for (auto& e:m.match) e.assign(n,0.f);
        for (auto& e:m.odds) e.assign(n,0.f);
        m.column.assign(n,0);
        auto probability=[&](std::istringstream& row) {
            std::string word; if (!(row>>word)) throw fail("Truncated row");
            if (word=="*") return 0.f;
            char* end=nullptr; const double v=std::strtod(word.c_str(),&end);
            if (*end || !(v>=0)) throw fail("Malformed number");
            return float(std::exp(-v));
        };
        auto transitions=[&](const std::string& text,int k) {
            std::istringstream row(text);
            m.tmm[k]=probability(row); m.tmi[k]=probability(row); m.tmd[k]=probability(row);
            m.tim[k]=probability(row); m.tii[k]=probability(row);
            m.tdm[k]=probability(row); m.tdd[k]=probability(row);
        };
        if (!std::getline(in,line)) throw fail("Missing transition header");
        if (!std::getline(in,line)) throw fail("Missing begin node");
        { std::istringstream row(line); std::string key; row>>key; if (key=="COMPO" && !std::getline(in,line)) throw fail("Missing begin node"); }
        // `line` holds the insert emissions of node 0, which are not used.
        if (!std::getline(in,line)) throw fail("Missing begin transitions");
        transitions(line,0);
        for (int k=1;k<=m.M;++k) {
            if (!std::getline(in,line)) throw fail("Truncated model");
            std::istringstream row(line); int node=0; row>>node;
            if (node!=k) throw fail("Unexpected node number");
            for (auto& e:m.match) e[k]=probability(row);
            std::string map; row>>map;
            m.column[k]=map=="-" ? 0 : std::atoi(map.c_str());
            if (!std::getline(in,line) || !std::getline(in,line)) throw fail("Truncated node");
            transitions(line,k);
        }
        if (!std::getline(in,line) || line.substr(0,2)!="//") throw fail("Missing end");
        // The last node has no successor.
        m.tmm[m.M]=m.tmi[m.M]=m.tmd[m.M]=m.tim[m.M]=m.tii[m.M]=m.tdm[m.M]=m.tdd[m.M]=0.f;
        // Local entry in proportion to how often a match state is used.
        std::vector<double> occupancy(n,0.);
        occupancy[1]=double(m.tmi[0])+double(m.tmm[0]);
        for (int k=2;k<=m.M;++k)
            occupancy[k]=occupancy[k-1]*(double(m.tmm[k-1])+double(m.tmi[k-1]))+(1.-occupancy[k-1])*double(m.tdm[k-1]);
        double z=0;
        for (int k=1;k<=m.M;++k) z+=occupancy[k]*double(m.M-k+1);
        for (int k=1;k<=m.M;++k) m.tbm[k]=float(occupancy[k]/z);
        // Out of the begin node only the entry exists.
        m.tmm[0]=m.tmi[0]=m.tmd[0]=m.tim[0]=m.tii[0]=m.tdm[0]=m.tdd[0]=0.f;
        const float uniform[4]={.25f,.25f,.25f,.25f};
        for (int b=0;b<4;++b) for (int k=1;k<=m.M;++k) m.odds[b][k]=m.match[b][k]/uniform[b];
        m.unknown(uniform,m.odds[4].data());
        m.ahead.assign(n+4,0.f); m.behind.assign(n+4,0.f);
        for (int k=4;k<=m.M+1;++k) m.ahead[k]=(k&3 ? m.ahead[k-1] : 1.f)*m.tdd[k-1];
        for (int k=m.M+1;k>=0;--k) {
            if ((k|3)>m.M+1) continue;
            m.behind[k]=((k&3)==3 ? 1.f : m.behind[k+1])*m.tdd[k];
        }
        return m;
    }
    // Odds of a base that is not A, C, G or T: the expected log-odds of the
    // four under the background, as HMMER scores a degenerate residue.
    void unknown(const float* background,float* out) const {
        out[0]=out[M+1]=0.f;
        for (int k=1;k<=M;++k) {
            double sum=0; bool possible=true;
            for (int b=0;b<4;++b) {
                if (!(match[b][k]>0)) { possible=false; break; }
                sum+=double(background[b])*std::log(double(match[b][k])/double(background[b]));
            }
            out[k]=possible ? float(std::exp(sum)) : 0.f;
        }
    }
};

// One strand of a contig, read in the direction of that strand.
struct Target {
    const char* bases=nullptr; int64_t length=0; bool reverse=false;
    static int code_of(unsigned char c) {
        switch (c) { case 'A': case 'a': return 0; case 'C': case 'c': return 1; case 'G': case 'g': return 2;
            case 'T': case 't': case 'U': case 'u': return 3; default: return 4; }
    }
    int code(int64_t t) const {
        const int b=code_of(static_cast<unsigned char>(reverse ? bases[length-1-t] : bases[t]));
        return reverse && b<4 ? 3-b : b;
    }
    char letter(int64_t t) const {
        static const char from[]="ACGTURYMKSWBDHVN",to[]="TGCAAYRKMSWVHDBN";
        char c=reverse ? bases[length-1-t] : bases[t];
        if (c>='a' && c<='z') c=char(c-'a'+'A');
        if (!reverse) return c;
        const char* at=std::strchr(from,c);
        return at && c ? to[at-from] : c;
    }
};

// The cells of the matrix that are computed: profile nodes lo..hi of every
// target row. Both bounds never decrease from one row to the next. A row
// without cells has lo == hi+1.
struct Band {
    int64_t origin=0;        // strand coordinate of row 1
    int rows=0;
    std::vector<int> lo,hi;  // rows 1..rows; entries 0 and rows+1 repeat their neighbours
    void resize(int64_t first,int count) { origin=first; rows=count; lo.assign(size_t(count)+2,1); hi.assign(size_t(count)+2,0); }
    void full(int64_t first,int count,int M) { resize(first,count); for (int i=1;i<=count;++i) { lo[i]=1; hi[i]=M; } settle(M); }
    // Clips to the profile and makes the bounds monotone by adding cells.
    void settle(int M) {
        const int empty=std::numeric_limits<int>::max();
        for (int i=1;i<=rows;++i) { lo[i]=std::max(lo[i],1); hi[i]=std::min(hi[i],M); if (lo[i]>hi[i]) lo[i]=empty; }
        // A row without cells takes the upper bound of the rows before it
        // and the lower bound of the rows after it.
        int run=0;
        for (int i=1;i<=rows;++i) { if (lo[i]!=empty) { hi[i]=std::max(hi[i],run); run=hi[i]; } else hi[i]=run; }
        run=M+1;
        for (int i=rows;i>=1;--i) { if (lo[i]!=empty) { lo[i]=std::min(lo[i],run); run=lo[i]; } else lo[i]=run; }
        for (int i=1;i<=rows;++i) if (lo[i]>hi[i]) { if (hi[i]==0) hi[i]=lo[i]-1; else lo[i]=hi[i]+1; }
        if (rows) { lo[0]=lo[1]; hi[0]=hi[1]; lo[size_t(rows)+1]=lo[rows]; hi[size_t(rows)+1]=hi[rows]; }
    }
    size_t cells() const { size_t n=0; for (int i=1;i<=rows;++i) n+=size_t(hi[i]-lo[i]+1); return n; }
};

struct Path {
    int ifrom=0,ito=0,kfrom=0,kto=0; // first and last matched row and node
    std::vector<int> row;            // per node kfrom..kto: the row matched to it, 0 where deleted
    std::vector<float> pp;           // posterior probability of that match
};

struct Hit {
    int64_t from=0,to=0;             // aligned bases, strand coordinates, half open
    int64_t env_from=0,env_to=0;     // envelope, strand coordinates, half open
    int hmm_from=0,hmm_to=0;         // first and last node, 1-based
    double score=0,bias=0,lnp=0,evalue=0;
    std::string aligned,confident;   // one character per node hmm_from..hmm_to
};

// A base of the target known to lie at a node of the profile.
struct Anchor { int64_t t; int k; };

// The best run of anchors that advance in target and profile together.
// A step gains the bases it adds, up to the length of a seed, and pays for
// the diagonals it crosses. `anchors` is sorted and made unique.
inline int chain(std::vector<Anchor>& anchors,int span,std::vector<Anchor>& out,std::vector<int>& score,std::vector<int>& back) {
    std::sort(anchors.begin(),anchors.end(),[](const Anchor& a,const Anchor& b) { return a.t!=b.t ? a.t<b.t : a.k<b.k; });
    anchors.erase(std::unique(anchors.begin(),anchors.end(),[](const Anchor& a,const Anchor& b) { return a.t==b.t && a.k==b.k; }),anchors.end());
    const int n=int(anchors.size());
    score.assign(size_t(n),0); back.assign(size_t(n),-1);
    int end=-1,top=0;
    for (int j=0;j<n;++j) {
        int best=span,from=-1;
        for (int i=j-1;i>=0 && i>=j-96;--i) {
            const int64_t dt=anchors[j].t-anchors[i].t; const int dk=anchors[j].k-anchors[i].k;
            if (dt<=0 || dk<=0) continue;
            const int64_t gap=dt>dk ? dt-dk : dk-dt;
            if (gap>256) continue;
            const int gain=int(std::min<int64_t>({dt,dk,span}))-(gap ? int(2+gap/2) : 0);
            if (score[i]+gain>best) { best=score[i]+gain; from=i; }
        }
        score[j]=best; back[j]=from;
        if (best>top) { top=best; end=j; }
    }
    out.clear();
    for (int j=end;j>=0;j=back[j]) out.push_back(anchors[j]);
    std::reverse(out.begin(),out.end());
    return top;
}

// Memory for the cells of a band, from the system and back to it: the
// pages are neither cleared nor touched before they are used, and a large
// band does not leave the allocator of its thread with what it returned.
class Pages {
    void* at_=nullptr; size_t bytes_=0;
public:
    Pages()=default;
    Pages(const Pages&)=delete; Pages& operator=(const Pages&)=delete;
    ~Pages() { release(); }
    void release() { if (at_) munmap(at_,bytes_); at_=nullptr; bytes_=0; }
    size_t bytes() const { return bytes_; }
    // At least `bytes`; what was stored before is not kept.
    void* reserve(size_t bytes) {
        if (bytes<=bytes_) return at_;
        release();
        const size_t round=size_t(1)<<21; bytes=(bytes+round-1)/round*round;
        void* got=mmap(nullptr,bytes,PROT_READ|PROT_WRITE,MAP_PRIVATE|MAP_ANONYMOUS,-1,0);
        if (got==MAP_FAILED) throw std::bad_alloc();
        at_=got; bytes_=bytes;
        return at_;
    }
};

struct Options {
    int width=24;          // band half-width at a seed
    int spread=2;          // the half-width grows by one for this many bases from the nearest seed
    int edge=3;            // a path this close to the band is aligned again in a wider one
    bool join=true;        // the regions of a locus are one envelope
    float within=1e-4f;    // a single region is aligned within the cells it passes through with this probability; 0: in the band
    int rest=24;           // bases of a region left by its hit that are aligned on their own
    int missing=16;        // profile columns absent at one end before the flank is searched in full
    int reach=1536;        // most extra bases searched there
    double flank=.05;      // chance probability of the Forward score of a flank below which it is aligned with the locus
    double residues=2e7;   // search space of the E-value (nhmmer -Z 10, both strands)
    double evalue=1e-7;    // hits above it are not reported
};

class Aligner {
    // Rows of M, I (and the alignment choices) of all band cells, one after
    // the other. A row is stored with the cells its neighbours read beyond
    // its own band; those hold zeros.
    Pages cells_; size_t room_=0; float *fm_=nullptr,*fi_=nullptr; uint8_t* choice_=nullptr;
    std::vector<ptrdiff_t> base_; std::vector<int> elo_,ehi_;
    std::vector<float> roll_[9],zero_,ninf_,unknown_;
    std::vector<float> fn_,fj_,fc_,fb_,fe_,ppn_,ppj_,ppc_,pb_,pe_; std::vector<double> lsf_;
    std::vector<uint8_t> from_; std::vector<int> arg_;
    int L_=0,M_=0;
    static constexpr float big=1099511627776.f; // 2^40

    struct Emission { const float* odds[5]; float factor[5]; };
    struct Length {
        float loop,move,eloop,emove;
        Length(int length,bool multihit) {
            const float nj=multihit ? 1.f : 0.f;
            move=(2.f+nj)/(float(length)+2.f+nj); loop=1.f-move;
            emove=multihit ? .5f : 1.f; eloop=multihit ? .5f : 0.f;
        }
    };
    void layout(const Band& band,int M) {
        L_=band.rows; M_=M;
        base_.resize(size_t(L_)+2); elo_.resize(size_t(L_)+2); ehi_.resize(size_t(L_)+2);
        ptrdiff_t at=M+2;
        for (int i=1;i<=L_;++i) {
            const int a=std::min(band.lo[i]-1,band.lo[i-1]),b=std::max({band.hi[i]+1,band.hi[i+1],a});
            elo_[i]=a; ehi_[i]=b; base_[i]=at-a; at+=b-a+1;
        }
        const size_t cells=size_t(at)+size_t(M)+2;
        if (cells>room_) {
            room_=std::max(cells+cells/4,most_kept);
            cells_.release();
            // The three arrays are read at the same index; apart by a
            // power of two they would share their place in the first
            // cache, and on Zen its way prediction too.
            const size_t skew=1104;
            fm_=static_cast<float*>(cells_.reserve(room_*9+12*skew));
            fi_=fm_+room_+skew; choice_=reinterpret_cast<uint8_t*>(fi_+room_+skew);
        }
        const size_t width=size_t(M)+3;
        for (auto& r:roll_) if (r.size()<width) r.resize(width);
        if (zero_.size()<width) { zero_.assign(width,0.f); ninf_.assign(width,-std::numeric_limits<float>::infinity()); }
        const size_t rows=size_t(L_)+2;
        if (fn_.size()<rows) {
            for (auto* v:{&fn_,&fj_,&fc_,&fb_,&fe_,&ppn_,&ppj_,&ppc_,&pb_,&pe_}) v->resize(rows+rows/4);
            lsf_.resize(fn_.size()); from_.resize(fn_.size()); arg_.resize(fn_.size());
        }
    }
    // Sets the cells of a stored row outside its band.
    void pad(float* row,int i,int lo,int hi,float value) const {
        for (int k=elo_[i];k<=std::min(lo-1,ehi_[i]);++k) row[k]=value;
        for (int k=std::max(hi+1,elo_[i]);k<=ehi_[i];++k) row[k]=value;
    }
    Emission emission(const Model& m,const float* background) {
        Emission e;
        for (int b=0;b<4;++b) { e.odds[b]=m.odds[b].data(); e.factor[b]=background ? .25f/background[b] : 1.f; }
        e.odds[4]=m.odds[4].data(); e.factor[4]=1.f;
        return e;
    }

    // Sum over all alignments within the band, as odds against the
    // background, in nats. Rows are rescaled as they grow. The flanking
    // states of every row are kept; the cells only on request.
    double forward(const Model& m,const Target& x,const Band& band,const Emission& em,const Length& len,bool store) {
        const float *tmm=m.tmm.data(),*tmi=m.tmi.data(),*tmd=m.tmd.data(),*tim=m.tim.data(),*tii=m.tii.data(),
            *tdm=m.tdm.data(),*tdd=m.tdd.data(),*tbm=m.tbm.data(),*ahead=m.ahead.data();
        float xN=1.f,xB=len.move,xJ=0.f,xC=0.f; double scale=0;
        fn_[0]=xN; fj_[0]=xJ; fc_[0]=xC; fb_[0]=xB; fe_[0]=0.f; lsf_[0]=0;
        const float *pm=zero_.data(),*pi=zero_.data(),*pd=zero_.data();
        for (int i=1;i<=L_;++i) {
            const int lo=band.lo[i],hi=band.hi[i];
            float* cm=store ? fm_+base_[i] : roll_[i&1].data();
            float* ci=store ? fi_+base_[i] : roll_[2+(i&1)].data();
            float* cd=roll_[4+(i&1)].data();
            pad(cm,i,lo,hi,0.f); pad(ci,i,lo,hi,0.f); pad(cd,i,lo,hi,0.f);
            float xE=0.f;
            if (lo<=hi) {
                const int c=x.code(band.origin+i-1);
                const float* e=em.odds[c]; const float r=em.factor[c],xb=xB;
                #pragma omp simd
                for (int k=lo;k<=hi;++k) {
                    const float v=xb*tbm[k]+pm[k-1]*tmm[k-1]+pi[k-1]*tim[k-1]+pd[k-1]*tdm[k-1];
                    cm[k]=v*(e[k]*r);
                    ci[k]=pm[k]*tmi[k]+pi[k]*tii[k];
                }
                // Four deletions at a time: what the matches of the four
                // contribute does not wait for the deletion before them.
                float d=0.f; int k=lo;
                for (;k<=hi && (k&3);++k) { d=cm[k-1]*tmd[k-1]+d*tdd[k-1]; cd[k]=d; }
                for (;k+3<=hi;k+=4) {
                    const float c0=cm[k-1]*tmd[k-1];
                    const float c1=cm[k]*tmd[k]+tdd[k]*c0;
                    const float c2=cm[k+1]*tmd[k+1]+tdd[k+1]*c1;
                    const float c3=cm[k+2]*tmd[k+2]+tdd[k+2]*c2;
                    cd[k]=c0+ahead[k]*d; cd[k+1]=c1+ahead[k+1]*d; cd[k+2]=c2+ahead[k+2]*d;
                    d=c3+ahead[k+3]*d; cd[k+3]=d;
                }
                for (;k<=hi;++k) { d=cm[k-1]*tmd[k-1]+d*tdd[k-1]; cd[k]=d; }
                #pragma omp simd reduction(+:xE)
                for (int k=lo;k<=hi;++k) xE+=cm[k]+cd[k];
            }
            xN*=len.loop;
            xC=xC*len.loop+xE*len.emove;
            xJ=xJ*len.loop+xE*len.eloop;
            xB=(xJ+xN)*len.move;
            if (xE>big) {
                const float s=1.f/xE;
                #pragma omp simd
                for (int k=lo;k<=hi;++k) { cm[k]*=s; ci[k]*=s; cd[k]*=s; }
                xN*=s; xC*=s; xJ*=s; xB*=s; scale+=std::log(double(xE)); xE=1.f;
            }
            fn_[i]=xN; fj_[i]=xJ; fc_[i]=xC; fb_[i]=xB; fe_[i]=xE; lsf_[i]=scale;
            pm=cm; pi=ci; pd=cd;
        }
        return xC>0 ? std::log(double(xC)*double(len.move))+scale : -std::numeric_limits<double>::infinity();
    }

    // Posterior probabilities: of a row being emitted by a flanking state,
    // and of the profile being entered after a row or left at it. With
    // `cells`, the stored Forward values of the match and insert cells are
    // replaced by their posterior probabilities too. Returns the total
    // again, as a check on the two passes.
    double backward(const Model& m,const Target& x,const Band& band,const Emission& em,const Length& len,double total,bool cells) {
        const float *tmm=m.tmm.data(),*tmi=m.tmi.data(),*tmd=m.tmd.data(),*tim=m.tim.data(),*tii=m.tii.data(),
            *tdm=m.tdm.data(),*tdd=m.tdd.data(),*tbm=m.tbm.data(),*behind=m.behind.data();
        float bN=0.f,bJ=0.f,bC=len.move; double scale=0;
        const float *nm=zero_.data(),*ni=zero_.data();
        float* g=roll_[6].data(); float* bd=roll_[7].data();
        for (int i=L_;i>=1;--i) {
            const int lo=band.lo[i],hi=band.hi[i];
            float* cm=roll_[i&1].data(); float* ci=roll_[2+(i&1)].data();
            pad(cm,i,lo,hi,0.f); pad(ci,i,lo,hi,0.f);
            float xB=0.f;
            if (i<L_) {
                const int c=x.code(band.origin+i);
                const float* e=em.odds[c]; const float r=em.factor[c];
                const int lo2=band.lo[i+1],hi2=band.hi[i+1];
                #pragma omp simd reduction(+:xB)
                for (int k=lo2;k<=hi2;++k) xB+=tbm[k]*(e[k]*r)*nm[k];
                #pragma omp simd
                for (int k=lo;k<=hi+1;++k) g[k]=(e[k]*r)*nm[k];
                bC*=len.loop;
            } else {
                for (int k=lo;k<=hi+1;++k) g[k]=0.f;
            }
            bJ=xB*len.move+bJ*len.loop;
            bN=xB*len.move+bN*len.loop;
            float xE=bC*len.emove+bJ*len.eloop;
            float top=bN;
            if (lo<=hi) {
                float d=0.f; bd[hi+1]=0.f; int k=hi;
                for (;k>=lo && (k&3)!=3;--k) { d=xE+tdm[k]*g[k+1]+tdd[k]*d; bd[k]=d; }
                for (;k-3>=lo;k-=4) {
                    const float c3=xE+tdm[k]*g[k+1];
                    const float c2=xE+tdm[k-1]*g[k]+tdd[k-1]*c3;
                    const float c1=xE+tdm[k-2]*g[k-1]+tdd[k-2]*c2;
                    const float c0=xE+tdm[k-3]*g[k-2]+tdd[k-3]*c1;
                    bd[k]=c3+behind[k]*d; bd[k-1]=c2+behind[k-1]*d; bd[k-2]=c1+behind[k-2]*d;
                    d=c0+behind[k-3]*d; bd[k-3]=d;
                }
                for (;k>=lo;--k) { d=xE+tdm[k]*g[k+1]+tdd[k]*d; bd[k]=d; }
                #pragma omp simd reduction(max:top)
                for (int k=lo;k<=hi;++k) {
                    const float v=xE+tmm[k]*g[k+1]+tmi[k]*ni[k]+tmd[k]*bd[k+1];
                    cm[k]=v; ci[k]=tim[k]*g[k+1]+tii[k]*ni[k];
                    top=std::max(top,v);
                }
            }
            if (top>big) {
                const float s=1.f/top;
                #pragma omp simd
                for (int k=lo;k<=hi;++k) { cm[k]*=s; ci[k]*=s; }
                bN*=s; bJ*=s; bC*=s; xB*=s; xE*=s; scale+=std::log(double(top));
            }
            const float here=float(std::exp(lsf_[i]+scale-total)),before=float(std::exp(lsf_[i-1]+scale-total))*len.loop;
            if (cells) {
                float* fm=fm_+base_[i]; float* fi=fi_+base_[i];
                #pragma omp simd
                for (int k=lo;k<=hi;++k) { fm[k]*=cm[k]*here; fi[k]*=ci[k]*here; }
            }
            ppn_[i]=fn_[i-1]*bN*before; ppj_[i]=fj_[i-1]*bJ*before; ppc_[i]=fc_[i-1]*bC*before;
            pb_[i]=fb_[i]*xB*here; pe_[i]=fe_[i]*xE*here;
            nm=cm; ni=ci;
        }
        // Before the first base: N loops into row 1 or enters the profile there.
        float xB=0.f;
        if (L_>=1) {
            const int c=x.code(band.origin);
            const float* e=em.odds[c]; const float r=em.factor[c];
            for (int k=band.lo[1];k<=band.hi[1];++k) xB+=tbm[k]*(e[k]*r)*nm[k];
        }
        pb_[0]=fb_[0]*xB*float(std::exp(scale-total));
        const float all=xB*len.move+bN*len.loop;
        return all>0 ? std::log(double(all))+scale : -std::numeric_limits<double>::infinity();
    }

    // The alignment with the largest expected number of correctly aligned
    // bases, one path per pass through the profile, in target order.
    void accuracy(const Band& band,const Length& len,std::vector<Path>& out) {
        const float none=-std::numeric_limits<float>::infinity();
        const bool multihit=len.eloop>0;
        float oN=0.f,oB=0.f,oJ=none,oC=none;
        const float *pm=ninf_.data(),*pi=ninf_.data(),*pd=ninf_.data();
        int hint=0;
        for (int i=1;i<=L_;++i) {
            const int lo=band.lo[i],hi=band.hi[i];
            float* cm=roll_[i&1].data(); float* ci=roll_[2+(i&1)].data(); float* cd=roll_[4+(i&1)].data();
            pad(cm,i,lo,hi,none); pad(ci,i,lo,hi,none); pad(cd,i,lo,hi,none);
            const float* ppm=fm_+base_[i]; const float* ppi=fi_+base_[i];
            uint8_t* choice=choice_+base_[i];
            float best=none;
            if (lo<=hi) {
                const float xb=oB;
                for (int k=lo;k<=hi;++k) {
                    float v=pm[k-1]; uint8_t c=0;
                    if (pi[k-1]>v) { v=pi[k-1]; c=1; }
                    if (pd[k-1]>v) { v=pd[k-1]; c=2; }
                    if (xb>v) { v=xb; c=3; }
                    cm[k]=v+ppm[k];
                    const bool insert=pi[k]>pm[k];
                    ci[k]=(insert ? pi[k] : pm[k])+ppi[k];
                    choice[k]=uint8_t(c|(insert ? 4 : 0));
                }
                float d=none;
                for (int k=lo;k<=hi;++k) {
                    const bool stay=d>cm[k-1];
                    d=stay ? d : cm[k-1]; cd[k]=d;
                    if (stay) choice[k]|=8;
                }
                #pragma omp simd reduction(max:best)
                for (int k=lo;k<=hi;++k) best=std::max(best,cm[k]);
                // The exit usually lies one node beyond that of the row before.
                int at=hint+1;
                if (at<lo || at>hi || cm[at]!=best) { at=hi; while (at>lo && cm[at]!=best) --at; }
                arg_[i]=at; hint=at;
            } else arg_[i]=0;
            oN+=ppn_[i];
            // Bit 0: C stays in C; bit 1: J stays in J; bit 2: B was entered from J.
            uint8_t from=0;
            const float stayC=oC+ppc_[i];
            if (!(best>none) || stayC>best) from|=1;
            oC=std::max(stayC,best);
            if (multihit) {
                const float stayJ=oJ+ppj_[i];
                if (!(best>none) || stayJ>best) from|=2;
                oJ=std::max(stayJ,best);
                if (!(oN>oJ)) from|=4;
                oB=std::max(oN,oJ);
            } else oB=oN;
            from_[i]=from;
            pm=cm; pi=ci; pd=cd;
        }
        out.clear();
        int i=L_;
        while (i>=1 && (from_[i]&1)) --i;
        while (i>=1) {
            Path path; int k=arg_[i]; if (k<1) break;
            path.ito=i; path.kto=k;
            std::vector<int> rows; std::vector<float> pps;
            int state=0;
            for (;;) {
                const uint8_t c=choice_[size_t(base_[i]+k)];
                if (state==0) {
                    rows.push_back(i); pps.push_back(fm_[size_t(base_[i]+k)]);
                    if ((c&3)==3) break;
                    state=c&3; --i; --k;
                } else if (state==1) { state=(c&4) ? 1 : 0; --i; }
                else { rows.push_back(0); pps.push_back(0.f); state=(c&8) ? 2 : 0; --k; }
                if (i<1 || k<1) throw std::logic_error("Alignment left the band");
            }
            path.ifrom=i; path.kfrom=k;
            path.row.assign(rows.rbegin(),rows.rend()); path.pp.assign(pps.rbegin(),pps.rend());
            out.push_back(std::move(path));
            // B(i-1) was entered from N, which ends the trace, or from J.
            int j=i-1;
            if (!multihit || j<1 || !(from_[j]&4)) break;
            while (j>=1 && (from_[j]&2)) --j;
            i=j;
        }
        std::reverse(out.begin(),out.end());
    }

    // The band rows of an envelope; rows outside the band have no cells.
    static Band cut(const Band& band,int64_t from,int64_t to,int M) {
        Band out; out.resize(from,int(to-from));
        for (int i=1;i<=out.rows;++i) {
            const int64_t source=from+i-1-band.origin+1;
            if (source>=1 && source<=band.rows) { out.lo[i]=band.lo[source]; out.hi[i]=band.hi[source]; }
            else if (source<1) { out.lo[i]=1; out.hi[i]=0; }
            else { out.lo[i]=M+1; out.hi[i]=M; }
        }
        out.settle(M);
        return out;
    }
    struct Denormals {
#if defined(__SSE__)
        unsigned saved=_mm_getcsr();
        Denormals() { _mm_setcsr(saved|0x8040); } // flush to zero, denormals are zero
        ~Denormals() { _mm_setcsr(saved); }
#endif
    };
    // Cells near the path the anchors lie on: between two anchors every
    // diagonal from one to the other, and `width` more on either side,
    // widening with the distance from the nearest anchor; before the first
    // and after the last, around its diagonal as far as the profile reaches.
    static Band around(const Model& m,const std::vector<Anchor>& chain,int64_t length,int width,int spread) {
        const Anchor first=chain.front(),last=chain.back();
        const int before=first.k-1,after=m.M-last.k;
        const int64_t start=std::max<int64_t>(0,first.t-before-(width+before/spread)-24);
        const int64_t end=std::min<int64_t>(length,last.t+after+(width+after/spread)+25);
        Band band; band.resize(start,int(end-start));
        size_t j=0;
        for (int i=1;i<=band.rows;++i) {
            const int64_t t=start+i-1; int64_t low,high,distance;
            if (t<=first.t) { low=high=first.t-first.k; distance=first.t-t; }
            else if (t>=last.t) { low=high=last.t-last.k; distance=t-last.t; }
            else {
                while (chain[j+1].t<=t) ++j;
                const int64_t a=chain[j].t-chain[j].k,b=chain[j+1].t-chain[j+1].k;
                low=std::min(a,b); high=std::max(a,b); distance=std::min(t-chain[j].t,chain[j+1].t-t);
            }
            const int64_t reach=width+distance/spread;
            band.lo[i]=int(std::max<int64_t>(t-high-reach,0)); band.hi[i]=int(std::min<int64_t>(t-low+reach,int64_t(m.M)+1));
        }
        band.settle(m.M);
        return band;
    }
    // Adds every cell before the first aligned base (left) or after the last
    // one (right) in which the missing part of the profile could still lie.
    static Band widen(const Band& band,const Model& m,int64_t length,bool left,int64_t first,int kfirst,bool right,int64_t last,int klast,int reach) {
        const int extra=std::max(64,std::min(m.maxl-m.M,reach));
        const int64_t old_end=band.origin+band.rows;
        const int64_t start=left ? std::max<int64_t>(0,std::min(band.origin,first-(kfirst-1)-extra)) : band.origin;
        const int64_t end=right ? std::min(length,std::max(old_end,last+(m.M-klast)+extra+1)) : old_end;
        Band out; out.resize(start,int(end-start));
        for (int i=1;i<=out.rows;++i) {
            const int64_t t=start+i-1,source=t-band.origin+1;
            if (source>=1 && source<=band.rows) { out.lo[i]=band.lo[source]; out.hi[i]=band.hi[source]; }
            else if (source<1) { out.lo[i]=1; out.hi[i]=0; }
            else { out.lo[i]=m.M+1; out.hi[i]=m.M; }
            if (left && t<=first+8) { out.lo[i]=1; out.hi[i]=std::max(out.hi[i],kfirst+8); }
            if (right && t>=last-8) { out.lo[i]=std::min(out.lo[i],klast-8); out.hi[i]=m.M; }
        }
        out.settle(m.M);
        return out;
    }
    std::vector<Path> paths_;
    std::vector<std::pair<int,int>> spans_; std::vector<std::pair<int64_t,int64_t>> pieces_;
    Band narrow_,first_; bool crowded_=false;
    double chance_=0; // ln of the probability that the Forward score of the last regions() band arises by chance

    // Rows near which the profile is occupied, from a pass that allows
    // several hits: first and last row of every region. The thresholds are
    // those of HMMER's domain definition.
    //
    // With `within` and a single region, `narrow_` becomes the band of the
    // cells that an alignment passes through with a probability of at
    // least `within`, and `margin` cells on either side of them, in every
    // row of the region. It is left without rows if a row has no such
    // cell, and `crowded_` tells whether they come within `margin` cells
    // of where `band` ends short of the profile.
    void regions(const Model& m,const Target& x,const Band& band,float within=0.f,int margin=0) {
        layout(band,m.M);
        const Length len(band.rows,true); const Emission em=emission(m,nullptr);
        const bool keep=within>0.f;
        const double total=forward(m,x,band,em,len,keep);
        cells+=band.cells();
        spans_.clear(); narrow_.rows=0; crowded_=false; chance_=0;
        if (!std::isfinite(total)) return;
        {
            // The score of the band as a whole, as the profile search scores
            // a window before it looks for hits in it.
            const double n=double(band.rows),null=n*std::log(n/(n+1))+std::log(1./(n+1)),bits=(total-null)/std::log(2.);
            chance_=bits<m.tau ? 0. : -m.lambda*(bits-m.tau);
        }
        backward(m,x,band,em,len,total,keep);
        const float start=.25f,extend=.10f;
        int i=-1; bool triggered=false;
        for (int j=1;j<=L_;++j) {
            const float occupied=1.f-(ppn_[j]+ppj_[j]+ppc_[j]);
            if (!triggered) {
                if (occupied-pb_[j-1]<extend) i=j; else if (i==-1) i=j;
                if (occupied>=start) triggered=true;
            } else if (occupied-pe_[j]<extend) {
                spans_.emplace_back(i,j);
                i=-1; triggered=false;
            }
        }
        if (keep && spans_.size()==1) {
            const int from=spans_[0].first,to=spans_[0].second;
            narrow_.resize(band.origin,band.rows);
            bool whole=true;
            for (int i=from;i<=to && whole;++i) {
                const int lo=band.lo[i],hi=band.hi[i];
                const float* pm=fm_+base_[i]; const float* pi=fi_+base_[i];
                int a=lo,b=hi;
                while (a<=hi && pm[a]+pi[a]<within) ++a;
                if (a>hi) { whole=false; break; }
                while (pm[b]+pi[b]<within) --b;
                if ((a-lo<margin && lo>1) || (hi-b<margin && hi<m.M)) crowded_=true;
                narrow_.lo[i]=std::max(lo,a-margin); narrow_.hi[i]=std::min(hi,b+margin);
            }
            if (!whole) narrow_.rows=0;
            else {
                // A row reaches the cell before the first of the next row:
                // the columns in between can only be deleted there.
                for (int i=from;i<to;++i) narrow_.hi[i]=std::min(band.hi[i],std::max(narrow_.hi[i],narrow_.lo[i+1]-1));
                narrow_.settle(m.M);
            }
        }
    }
    // One pass through the profile within an envelope: alignment and score.
    struct Scored { Path path; double envelope=0,standard=0; int rows=0; bool touched=false; };
    bool score(const Model& m,const Target& x,const Band& band,int64_t from,int64_t to,int edge,Scored& out,double* check) {
        const Band env=cut(band,from,to,m.M);
        layout(env,m.M);
        const int n=env.rows;
        const Length len(n,false);
        // Background moved towards the composition of the envelope.
        double count[4]={0,0,0,0}; bool unknown=false;
        for (int64_t t=from;t<to;++t) {
            const int c=x.code(t);
            if (c<4) count[c]+=1; else { unknown=true; for (double& v:count) v+=.25; }
        }
        const double smooth=25./double(std::min<int64_t>(100,std::max<int64_t>(50,x.length)));
        float background[4];
        for (int b=0;b<4;++b) background[b]=float(smooth*.25+(1.-smooth)*count[b]/double(n));
        Emission em=emission(m,background);
        if (unknown) {
            if (unknown_.size()<size_t(m.M)+2) unknown_.resize(size_t(m.M)+2);
            m.unknown(background,unknown_.data()); em.odds[4]=unknown_.data();
        }
        out.envelope=forward(m,x,env,em,len,true);
        cells+=env.cells();
        if (!std::isfinite(out.envelope)) return false;
        const double again=backward(m,x,env,em,len,out.envelope,true);
        if (check) *check=again-out.envelope;
        accuracy(env,len,paths_);
        if (paths_.empty()) return false;
        out.path=std::move(paths_[0]); out.rows=n; out.touched=false;
        for (size_t j=0;j<out.path.row.size() && !out.touched;++j) {
            const int i=out.path.row[j],k=out.path.kfrom+int(j);
            if (i) out.touched=(k-env.lo[i]<edge && env.lo[i]>1) || (env.hi[i]-k<edge && env.hi[i]<m.M);
        }
        const Emission plain=emission(m,nullptr);
        out.standard=forward(m,x,env,plain,len,false);
        cells+=env.cells();
        return true;
    }
public:
    size_t cells=0;   // band cells filled by Forward passes since the last reset
    int repeats=0;    // loci aligned again in a wider band
    int searched=0;   // loci whose flanks were searched for a missing part of the profile
    int joined=0;     // of those, loci aligned again together with a flank
    int narrowed_hits=0; // regions aligned within the cells they are likely to pass through
    int widened=0;       // regions aligned in the whole band after that failed

    // The regions of a band, as (first base, end) in strand coordinates.
    std::vector<std::pair<int64_t,int64_t>> occupied(const Model& m,const Target& x,const Band& band) {
        Denormals guard;
        regions(m,x,band);
        std::vector<std::pair<int64_t,int64_t>> out;
        for (const auto& s:spans_) out.emplace_back(band.origin+s.first-1,band.origin+s.second);
        return out;
    }

    // One hit in the envelope from..to (strand coordinates, half open),
    // within the cells of `band`. An envelope that reaches more than 20
    // bases beyond the alignment is cut back to that and scored again.
    // False if nothing aligns there.
    bool rescore(const Model& m,const Target& x,const Band& band,int64_t from,int64_t to,const Options& options,Hit& hit,
                 double* check=nullptr,bool* touched=nullptr,bool trim=true) {
        Denormals guard;
        from=std::max<int64_t>(from,0); to=std::min(to,x.length);
        if (to-from<1) return false;
        Scored s;
        if (!score(m,x,band,from,to,options.edge,s,check)) return false;
        const int64_t first=from+s.path.ifrom-1,last=from+s.path.ito;
        if (trim && (from<first-20 || to>last+20)) {
            from=std::max(from,first-20); to=std::min(to,last+20);
            if (!score(m,x,band,from,to,options.edge,s,check)) return false;
        }
        if (touched) *touched=s.touched;
        const Path& path=s.path;
        const double envelope=std::min(s.envelope,s.standard),correction=s.standard-envelope;
        const double aligned=double(path.ito-path.ifrom+1),length=double(s.rows),window=double(m.maxl);
        if (aligned<8) return false;
        double nats=envelope;
        nats-=2*std::log(2./(length+2));
        nats+=2*std::log(2./(window+2));
        nats-=(length-aligned)*std::log(length/(length+2));
        nats+=(std::max(window,length)-aligned)*std::log(window/(window+2));
        const double longest=std::max(window,length);
        const double null=longest*std::log(longest/(longest+1))+std::log(1./(longest+1));
        hit.score=(nats-null)/std::log(2.);
        hit.bias=correction/std::log(2.);
        hit.lnp=(hit.score<m.tau ? 0. : -m.lambda*(hit.score-m.tau))+std::log(options.residues/window);
        hit.evalue=std::exp(hit.lnp);
        hit.from=from+path.ifrom-1; hit.to=from+path.ito;
        hit.env_from=from; hit.env_to=to;
        hit.hmm_from=path.kfrom; hit.hmm_to=path.kto;
        const size_t width=size_t(path.kto-path.kfrom+1);
        hit.aligned.assign(width,'-'); hit.confident.assign(width,'-');
        for (size_t j=0;j<width;++j) {
            if (!path.row[j]) continue;
            const char c=x.letter(from+path.row[j]-1);
            hit.aligned[j]=c;
            // The posterior classes HMMER prints as 9 and *.
            const float p=path.pp[j]+.05f;
            if ((c=='A' || c=='C' || c=='G' || c=='T') && (p>=1.f || int(p*10.f)>=9)) hit.confident[j]=c;
        }
        return true;
    }

    // The reportable hits within a band. A region is aligned as one pass
    // through the profile. Where the profile is likely to be left and
    // entered again within a region, HMMER samples alignments and reports
    // the parts or the whole as the samples fall, which differs between
    // nearly identical loci; here the whole is one hit whenever a single
    // pass explains it best, across deleted profile columns if need be,
    // and what that pass leaves of the region is looked at again.
    // True if an alignment ran along the edge of the band.
    bool hits_of(const Model& m,const Target& x,const Band& band,const Options& options,std::vector<Hit>& hits) {
        regions(m,x,band,options.within,options.edge+1);
        bool touched=false;
        // A single region is aligned within the cells it is likely to pass
        // through. Should the alignment still run along their edge, or the
        // cells come close to the edge of the band, the band decides.
        const bool narrowed=options.within>0.f && spans_.size()==1 && narrow_.rows && !crowded_;
        if (narrowed) std::swap(narrow_,first_);
        // rescore() lays its own rows over those of the regions.
        // The band follows seeds that advance in target and profile
        // together, so its regions are parts of one locus in profile
        // order. Whether the pass that allows several hits leaves the
        // profile between two of them depends on how many cells the band
        // has there; the regions are therefore one envelope, and the single
        // pass decides whether it crosses from one to the next.
        pieces_.clear();
        if (options.join && !spans_.empty())
            pieces_.emplace_back(band.origin+spans_.front().first-1,band.origin+spans_.back().second);
        else for (const auto& span:spans_) pieces_.emplace_back(band.origin+span.first-1,band.origin+span.second);
        for (size_t r=0;r<pieces_.size();++r) {
            const auto piece=pieces_[r];
            Hit hit; bool edge=false,found;
            if (r==0 && narrowed) {
                found=rescore(m,x,first_,piece.first,piece.second,options,hit,nullptr,&edge);
                if (!found || edge) { ++widened; found=rescore(m,x,band,piece.first,piece.second,options,hit,nullptr,&edge); }
                else ++narrowed_hits;
            } else found=rescore(m,x,band,piece.first,piece.second,options,hit,nullptr,&edge);
            if (!found) continue;
            touched=touched || edge;
            if (hit.evalue>options.evalue) continue;
            if (hit.from-piece.first>=options.rest) pieces_.emplace_back(piece.first,hit.from);
            if (piece.second-hit.to>=options.rest) pieces_.emplace_back(hit.to,piece.second);
            hits.push_back(std::move(hit));
        }
        return touched;
    }

    // The hits of one locus, given anchors that advance in target and
    // profile together.
    void locate(const Model& m,const Target& x,const std::vector<Anchor>& anchors,const Options& options,std::vector<Hit>& hits) {
        if (anchors.empty()) return;
        Denormals guard;
        const size_t before=hits.size();
        int width=options.width,spread=options.spread;
        Band band=around(m,anchors,x.length,width,spread);
        for (int attempt=0;;++attempt) {
            hits.resize(before);
            const bool touched=hits_of(m,x,band,options,hits);
            if (!touched || attempt==2) break;
            width*=4; spread=std::max(1,spread/2); ++repeats;
            band=around(m,anchors,x.length,width,spread);
        }
        if (hits.size()==before) { release(); return; }
        std::sort(hits.begin()+ptrdiff_t(before),hits.end(),[](const Hit& a,const Hit& b) { return a.from<b.from; });
        // A profile end that the alignment does not reach although the
        // target goes on: the missing part may lie further off than the
        // band allows. Every cell it could lie in is searched on its own;
        // if the profile is occupied anywhere there and those cells score
        // as chance rarely does, the locus is aligned again with them, and
        // whether that is one hit or two is decided as for any other
        // region. Of the flanks that the profile merely touches, one in
        // fifty changed the alignment.
        const Hit a=hits[before],b=hits.back();
        const bool left=a.hmm_from-1>=options.missing && a.from>=options.missing;
        const bool right=m.M-b.hmm_to>=options.missing && x.length-b.to>=options.missing;
        if (!left && !right) { release(); return; }
        ++searched;
        const int extra=std::max(64,std::min(m.maxl-m.M,options.reach));
        bool join_left=false,join_right=false;
        const double limit=std::log(options.flank);
        if (left) {
            const int64_t start=std::max<int64_t>(0,a.from-(a.hmm_from-1)-extra);
            Band side; side.resize(start,int(a.from-start));
            for (int i=1;i<=side.rows;++i) { side.lo[i]=1; side.hi[i]=a.hmm_from+8; }
            side.settle(m.M);
            regions(m,x,side);
            join_left=!spans_.empty() && chance_<=limit;
        }
        if (right) {
            const int64_t end=std::min<int64_t>(x.length,b.to+(m.M-b.hmm_to)+extra);
            Band side; side.resize(b.to,int(end-b.to));
            for (int i=1;i<=side.rows;++i) { side.lo[i]=b.hmm_to-8; side.hi[i]=m.M; }
            side.settle(m.M);
            regions(m,x,side);
            join_right=!spans_.empty() && chance_<=limit;
        }
        if (join_left || join_right) {
            ++joined;
            band=widen(band,m,x.length,join_left,a.from,a.hmm_from,join_right,b.to-1,b.hmm_to,options.reach);
            hits.resize(before);
            hits_of(m,x,band,options,hits);
        }
        std::sort(hits.begin()+ptrdiff_t(before),hits.end(),[](const Hit& a,const Hit& b) { return a.from<b.from; });
        release();
    }
    // The cells of an unusually large band are returned rather than kept
    // by every thread that ever met one.
    void release() {
        if (room_<=most_kept) return;
        cells_.release(); room_=0; fm_=fi_=nullptr; choice_=nullptr;
        ++released;
    }
    static constexpr size_t most_kept=size_t(1)<<21;
    int released=0;
};

}  // namespace profile
}  // namespace rabbit_tree

#endif
