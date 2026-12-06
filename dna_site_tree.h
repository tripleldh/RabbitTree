#pragma once

// Native DNA-site likelihood refinement of an existing Sketch tree.  The
// caller supplies sequences and a topology, never a reference tree or labels.
#include "dna_site_model.h"
#include "placement.h"
#include <cstdint>
#include <functional>
#include <set>
#include <unordered_map>
#include <omp.h>

namespace rabbit_tree { namespace site {

inline unsigned char base_mask(char c) {
    switch (std::toupper(static_cast<unsigned char>(c))) {
    case 'A': return 1; case 'C': return 2; case 'G': return 4; case 'T': case 'U': return 8;
    case 'R': return 5; case 'Y': return 10; case 'S': return 6; case 'W': return 9;
    case 'K': return 12; case 'M': return 3; case 'B': return 14; case 'D': return 13;
    case 'H': return 11; case 'V': return 7; case 'N': case 'X': case '?': case '-': return 15;
    default: throw std::runtime_error("Invalid DNA alignment character");
    }
}

struct Alignment {
    std::vector<std::string> names, sequences;
    size_t columns = 0;
    static Alignment read(const std::string& path) {
        std::ifstream in(path); if (!in) throw std::runtime_error("Cannot open alignment");
        Alignment a; std::string line; std::set<std::string> seen;
        while (std::getline(in,line)) {
            if (line.empty()) continue;
            if (line[0]=='>') {
                std::istringstream s(line.substr(1)); std::string name; s>>name;
                if (name.empty() || !seen.insert(name).second) throw std::runtime_error("Duplicate/empty alignment name");
                a.names.push_back(name); a.sequences.emplace_back();
            } else {
                if (a.names.empty()) throw std::runtime_error("FASTA sequence without header");
                for(char c:line) if (!std::isspace(static_cast<unsigned char>(c))) {
                    (void)base_mask(c); a.sequences.back().push_back(c);
                }
            }
        }
        if(a.names.size()<4) throw std::runtime_error("At least four sequences required");
        a.columns=a.sequences[0].size();
        if(!a.columns) throw std::runtime_error("Empty alignment");
        for(auto& s:a.sequences) if(s.size()!=a.columns) throw std::runtime_error("Unequal alignment lengths");
        return a;
    }
    std::array<double,4> frequencies() const {
        std::array<double,4> f{{.5,.5,.5,.5}};
        for(auto& s:sequences) for(char c:s) {
            unsigned b=base_mask(c);
            for(int k=0;k<4;++k) if(b==unsigned(1<<k)) ++f[k];
        }
        double n=std::accumulate(f.begin(),f.end(),0.); for(auto& x:f)x/=n; return f;
    }
};

struct Patterns {
    std::vector<std::vector<unsigned char>> states; // leaf x pattern
    std::vector<double> weights;
    size_t columns=0;
    static Patterns make(const Alignment& a, size_t limit=0) {
        Patterns p; p.states.resize(a.names.size());
        const size_t n=limit?std::min(limit,a.columns):a.columns;
        std::unordered_map<std::string,size_t> ids;
        for(size_t c=0;c<n;++c) {
            const size_t column=limit?(c*a.columns/n):c;
            std::string key(a.names.size(),'\0');
            for(size_t j=0;j<a.names.size();++j) key[j]=char(base_mask(a.sequences[j][column]));
            auto found=ids.emplace(key,p.weights.size());
            if(found.second) {
                p.weights.push_back(1);
                for(size_t j=0;j<a.names.size();++j) p.states[j].push_back(static_cast<unsigned char>(key[j]));
            } else ++p.weights[found.first->second];
        }
        p.columns=n; return p;
    }
    size_t size() const {return weights.size();}
};

struct Edge { int u,v; double length; };
struct Graph {
    std::vector<Edge> edges;
    std::vector<std::vector<int>> adj;
    std::vector<int> leaf;
    std::vector<std::string> names;
    int root=-1;
    int other(int e,int v) const {return edges[e].u==v?edges[e].v:edges[e].u;}
    int direction(int e,int from) const {return 2*e+(edges[e].u==from?0:1);}
    void rebuild() {
        adj.assign(leaf.size(),{});
        for(size_t e=0;e<edges.size();++e) {
            adj[edges[e].u].push_back(int(e)); adj[edges[e].v].push_back(int(e));
        }
        root=-1;
        for(size_t v=0;v<leaf.size();++v) if(leaf[v]<0 && !adj[v].empty()) {
            if(adj[v].size()!=3) throw std::runtime_error("Native site refinement requires an unrooted binary tree");
            if(root<0) root=int(v);
        }
        if(root<0) throw std::runtime_error("No internal root");
    }
    static Graph read(const std::string& path,const Alignment& a) {
        auto t=BackboneTree::read(path); Graph g; g.leaf.assign(t.nodes.size(),-1);
        g.names=a.names; std::map<std::string,int> id;
        for(size_t i=0;i<a.names.size();++i) id.emplace(a.names[i],int(i));
        if(id.size()!=t.tips.size()) throw std::runtime_error("Tree/alignment leaf counts differ");
        for(auto& x:t.tips) {
            auto it=id.find(x.first); if(it==id.end()) throw std::runtime_error("Tree/alignment names differ");
            g.leaf[x.second]=it->second;
        }
        for(size_t v=1;v<t.nodes.size();++v)
            g.edges.push_back({t.nodes[v].parent,int(v),std::max(1e-8,t.nodes[v].length)});
        // A degree-two Newick root is representational, not a biological edge.
        if(t.nodes[0].children.size()==2) {
            int x=t.nodes[0].children[0],y=t.nodes[0].children[1]; double length=0;
            std::vector<Edge> kept;
            for(auto e:g.edges) {if(e.u==0)length+=e.length; else kept.push_back(e);}
            kept.push_back({x,y,length}); g.edges=std::move(kept);
        }
        g.rebuild(); return g;
    }
    void write(const std::string& path) const {
        std::ofstream out(path); if(!out) throw std::runtime_error("Cannot write tree");
        out<<std::setprecision(12);
        std::function<void(int,int)> emit=[&](int v,int parent) {
            if(leaf[v]>=0) out<<names[leaf[v]];
            else {out<<'('; bool first=true; for(int e:adj[v]) {
                int w=other(e,v); if(w==parent)continue;
                if(!first)out<<',';
                first=false; emit(w,v); out<<':'<<edges[e].length;
            } out<<')';}
        };
        emit(root,-1); out<<";\n";
    }
};

inline double logsum4(const double* x) {
    double m=*std::max_element(x,x+4),s=0;
    for(int c=0;c<4;++c)s+=std::exp(x[c]-m);
    return m+std::log(s*.25);
}

// Directed conditional likelihoods exclude the edge they point through.
// Separate category scales are essential: Gamma is a mixture, not CAT.
struct Messages {
    size_t sites=0;
    std::vector<float> value;
    std::vector<double> scale;
    double likelihood=0;
    const float* at(int d,size_t s,int c) const {return &value[(size_t(d)*sites+s)*16+c*4];}
    double logscale(int d,size_t s,int c) const {return scale[(size_t(d)*sites+s)*4+c];}
};

inline Messages messages(const Graph& g,const Patterns& p,const Model& m,bool directions=true) {
    Messages cache; cache.sites=p.size();
    cache.value.resize(g.edges.size()*2*p.size()*16);
    cache.scale.resize(g.edges.size()*2*p.size()*4);
    std::vector<int> order{g.root},parent(g.adj.size(),-1),pe(g.adj.size(),-1);
    for(size_t i=0;i<order.size();++i) for(int e:g.adj[order[i]]) {
        int w=g.other(e,order[i]); if(w==parent[order[i]])continue;
        parent[w]=order[i]; pe[w]=e; order.push_back(w);
    }
    std::vector<std::array<Matrix,4>> trans(g.edges.size());
    for(size_t e=0;e<g.edges.size();++e)for(int c=0;c<4;++c)
        trans[e][c]=m.transition(g.edges[e].length,m.gamma_rates[c]);
    std::vector<double> site_ll(p.size());
    #pragma omp parallel for schedule(static)
    for(size_t block=0;block<(p.size()+31)/32;++block) {
        const size_t start=block*32,end=std::min(start+32,p.size());
        auto combine=[&](int v,int exclude,size_t s,int c,double* out,double& sc) {
            sc=0;
            unsigned mask=g.leaf[v]>=0?p.states[g.leaf[v]][s]:15;
            for(int a=0;a<4;++a)out[a]=(mask&(1<<a))?1.:0.;
            for(int e:g.adj[v]) if(e!=exclude) {
                int d=g.direction(e,g.other(e,v)); auto z=cache.at(d,s,c); auto& t=trans[e][c];
                for(int a=0;a<4;++a) {
                    double sum=0; for(int b=0;b<4;++b)sum+=t[4*a+b]*z[b]; out[a]*=sum;
                }
                sc+=cache.logscale(d,s,c);
                const double maximum=*std::max_element(out,out+4);
                if(maximum>0) {for(int a=0;a<4;++a)out[a]/=maximum; sc+=std::log(maximum);}
            }
        };
        auto save=[&](int v,int e) {
            int d=g.direction(e,v);
            for(size_t s=start;s<end;++s)for(int c=0;c<4;++c) {
                double out[4],sc; combine(v,e,s,c,out,sc);
                size_t off=(size_t(d)*p.size()+s);
                for(int a=0;a<4;++a)cache.value[off*16+c*4+a]=float(out[a]);
                cache.scale[off*4+c]=sc;
            }
        };
        for(auto it=order.rbegin();it!=order.rend();++it) if(*it!=g.root)save(*it,pe[*it]);
        for(size_t s=start;s<end;++s) {
            double logs[4]; for(int c=0;c<4;++c) {
                double out[4],sc; combine(g.root,-1,s,c,out,sc);
                double sum=0;for(int a=0;a<4;++a)sum+=m.pi[a]*out[a];
                logs[c]=sc+std::log(std::max(sum,1e-300));
            } site_ll[s]=p.weights[s]*logsum4(logs);
        }
        if(directions) for(int v:order)for(int e:g.adj[v]) if(e!=pe[v])save(v,e);
    }
    // Deterministic accumulation independent of thread scheduling.
    cache.likelihood=std::accumulate(site_ll.begin(),site_ll.end(),0.);
    return cache;
}

struct Coefficients {
    std::vector<std::array<double,16>> a;
    std::vector<double> offset;
    const Patterns* patterns=nullptr;
    const Model* model=nullptr;
    double score(double t,double* first=nullptr,double* second=nullptr) const {
        double ex[16],dx[16],dd[16];
        for(int c=0;c<4;++c)for(int k=0;k<4;++k) {
            int j=4*c+k; double r=model->gamma_rates[c]*model->eigenvalues[k];
            ex[j]=std::exp(r*t);dx[j]=r*ex[j];dd[j]=r*dx[j];
        }
        double result=0,d=0,d2=0;
        for(size_t s=0;s<a.size();++s) {
            double v=0,v1=0,v2=0;
            for(int j=0;j<16;++j) {v+=a[s][j]*ex[j];if(first || second){v1+=a[s][j]*dx[j];v2+=a[s][j]*dd[j];}}
            v=std::max(v,1e-300); double w=patterns->weights[s]; result+=w*(std::log(v)+offset[s]);
            if(first || second){d+=w*v1/v;d2+=w*(v2/v-(v1/v)*(v1/v));}
        }
        if(first)*first=d;
        if(second)*second=d2;
        return result;
    }
    std::pair<double,double> fit(double initial,int steps=8) const {
        double t=std::max(1e-8,std::min(10.,initial)),best=score(t);
        for(double probe:{.001,.01,.1}) {double ll=score(probe);if(ll>best){t=probe;best=ll;}}
        for(int it=0;it<steps;++it) {
            double d,dd;score(t,&d,&dd);
            double delta=dd<0?-d/dd:std::copysign(std::max(.01,t*.5),d);
            delta=std::max(-t*.8,std::min(std::max(.1,t*2),delta));
            bool improved=false;
            for(int back=0;back<8;++back) {
                double next=std::max(1e-8,std::min(10.,t+delta));
                double ll=score(next);
                if(ll>best+1e-8){t=next;best=ll;improved=true;break;}
                delta*=.5;
            }
            if(!improved)break;
        } return {t,best};
    }
};

inline void spectral_product(const Model& m,const double* x,const double* y,double factor,double* a) {
    for(int k=0;k<4;++k) {
        double left=0,right=0;
        for(int b=0;b<4;++b) {double q=std::sqrt(m.pi[b])*m.eigenvectors[b][k];left+=q*x[b];right+=q*y[b];}
        a[k]=left*right*factor;
    }
}

inline Coefficients edge_coefficients(const Graph&,const Patterns& p,const Model& m,const Messages& cache,int e) {
    Coefficients out;out.patterns=&p;out.model=&m;out.a.resize(p.size());out.offset.resize(p.size());
    int d=2*e;
    for(size_t s=0;s<p.size();++s) {
        double sc[4];for(int c=0;c<4;++c)sc[c]=cache.logscale(d,s,c)+cache.logscale(d+1,s,c);
        double top=*std::max_element(sc,sc+4);out.offset[s]=top;
        for(int c=0;c<4;++c) {
            double x[4],y[4];for(int b=0;b<4;++b){x[b]=cache.at(d,s,c)[b];y[b]=cache.at(d+1,s,c)[b];}
            spectral_product(m,x,y,.25*std::exp(sc[c]-top),&out.a[s][4*c]);
        }
    }return out;
}

struct Neighborhood {
    int central,u,v;
    std::array<int,4> edge,node,dir;
    std::array<double,5> lengths;
};
inline Neighborhood neighborhood(const Graph& g,int e) {
    Neighborhood n;n.central=e;n.u=g.edges[e].u;n.v=g.edges[e].v;int i=0;
    for(int v:{n.u,n.v})for(int f:g.adj[v])if(f!=e) {
        n.edge[i]=f;n.node[i]=g.other(f,v);n.dir[i]=g.direction(f,n.node[i]);n.lengths[i]=g.edges[f].length;++i;
    }
    if(i!=4)throw std::runtime_error("Invalid NNI neighborhood");
    n.lengths[4]=g.edges[e].length;return n;
}
inline std::array<int,4> pairing(int alternative) {
    if(alternative==0)return {{0,1,2,3}};
    if(alternative==1)return {{0,2,1,3}};
    if(alternative==2)return {{0,3,2,1}};
    throw std::runtime_error("Invalid NNI alternative");
}

inline Coefficients local_coefficients(const Patterns& p,const Model& m,const Messages& cache,
                                      const Neighborhood& n,int alternative,const std::array<double,5>& lengths,int varying=4) {
    auto perm=pairing(alternative);int mate[4],opp[4][2];
    for(int j=0;j<4;++j){int i=perm[j];mate[i]=perm[j^1];opp[i][0]=perm[(j<2)?2:0];opp[i][1]=perm[(j<2)?3:1];}
    std::array<std::array<Matrix,4>,5> trans;
    for(int i=0;i<5;++i)if(i!=varying)for(int c=0;c<4;++c)trans[i][c]=m.transition(lengths[i],m.gamma_rates[c]);
    Coefficients out;out.patterns=&p;out.model=&m;out.a.resize(p.size());out.offset.resize(p.size());
    for(size_t s=0;s<p.size();++s) {
        double sc[4]{};for(int c=0;c<4;++c)for(int i=0;i<4;++i)sc[c]+=cache.logscale(n.dir[i],s,c);
        double top=*std::max_element(sc,sc+4);out.offset[s]=top;
        for(int c=0;c<4;++c) {
            double z[4][4]{},x[4],y[4];
            for(int i=0;i<4;++i)if(i!=varying) {
                auto message=cache.at(n.dir[i],s,c);
                for(int a=0;a<4;++a)for(int b=0;b<4;++b)z[i][a]+=trans[i][c][4*a+b]*message[b];
            }
            if(varying==4)for(int a=0;a<4;++a){x[a]=z[perm[0]][a]*z[perm[1]][a];y[a]=z[perm[2]][a]*z[perm[3]][a];}
            else for(int a=0;a<4;++a) {
                x[a]=cache.at(n.dir[varying],s,c)[a];double sum=0;
                for(int b=0;b<4;++b)sum+=trans[4][c][4*a+b]*z[opp[varying][0]][b]*z[opp[varying][1]][b];
                y[a]=z[mate[varying]][a]*sum;
            }
            spectral_product(m,x,y,.25*std::exp(sc[c]-top),&out.a[s][4*c]);
        }
    }return out;
}

struct Candidate {int edge=0,alternative=0;double gain=0,baseline=0,likelihood=0;std::array<double,5> lengths;};
inline Candidate fit_local(const Patterns& p,const Model& m,const Messages& cache,const Neighborhood& n,int alt,int passes=2) {
    Candidate out;out.edge=n.central;out.alternative=alt;out.lengths=n.lengths;
    for(int pass=0;pass<passes;++pass)for(int i:{4,0,1,2,3}) {
        auto c=local_coefficients(p,m,cache,n,alt,out.lengths,i);auto result=c.fit(out.lengths[i]);out.lengths[i]=result.first;
    }
    out.likelihood=local_coefficients(p,m,cache,n,alt,out.lengths).score(out.lengths[4]);return out;
}
inline void apply_candidate(Graph& g,const Candidate& candidate) {
    auto n=neighborhood(g,candidate.edge);auto perm=pairing(candidate.alternative);
    for(int j=0;j<4;++j) {
        int i=perm[j],attach=j<2?n.u:n.v;auto& e=g.edges[n.edge[i]];
        if(e.u==n.node[i])e.v=attach;else e.u=attach;e.length=candidate.lengths[i];
    }
    g.edges[n.central].length=candidate.lengths[4];g.rebuild();
}

// All parallel branch proposals are checked together by a fresh full-tree
// likelihood. Stale messages never justify accepting a worsening tree.
inline double branch_pass(Graph& g,const Patterns& p,const Model& m) {
    auto cache=messages(g,p,m);auto before=g.edges;std::vector<double> proposed(g.edges.size());
    #pragma omp parallel for schedule(dynamic,1)
    for(size_t e=0;e<g.edges.size();++e)proposed[e]=edge_coefficients(g,p,m,cache,int(e)).fit(g.edges[e].length).first;
    cache.value.clear();cache.value.shrink_to_fit();cache.scale.clear();cache.scale.shrink_to_fit();
    for(int back=0;back<9;++back) {
        double fraction=std::ldexp(1.,-back);
        for(size_t e=0;e<g.edges.size();++e)g.edges[e].length=before[e].length+fraction*(proposed[e]-before[e].length);
        double ll=messages(g,p,m,false).likelihood;
        if(ll>=cache.likelihood+1e-6)return ll;
    }
    g.edges=before;return cache.likelihood;
}

struct RoundResult {double before=0,after=0;int alternatives=0,shortlisted=0,accepted=0;std::vector<Candidate> tested,chosen;};
inline RoundResult nni_round(Graph& g,const Patterns& p,const Patterns& screening,const Model& m,int budget) {
    RoundResult result;
    std::vector<int> internal;for(size_t e=0;e<g.edges.size();++e)
        if(g.leaf[g.edges[e].u]<0 && g.leaf[g.edges[e].v]<0)internal.push_back(int(e));
    result.alternatives=int(2*internal.size());
    auto screen=messages(g,screening,m);std::vector<Candidate> ranked(internal.size()*2);
    #pragma omp parallel for schedule(dynamic,1)
    for(size_t j=0;j<internal.size();++j) {
        auto n=neighborhood(g,internal[j]);auto base=local_coefficients(screening,m,screen,n,0,n.lengths).fit(n.lengths[4]);
        for(int alt=1;alt<=2;++alt) {
            auto fit=local_coefficients(screening,m,screen,n,alt,n.lengths).fit(n.lengths[4]);
            Candidate c;c.edge=n.central;c.alternative=alt;c.gain=fit.second-base.second;ranked[2*j+alt-1]=c;
        }
    }
    screen=Messages{};
    std::sort(ranked.begin(),ranked.end(),[](const Candidate&a,const Candidate&b){
        if(a.gain!=b.gain)return a.gain>b.gain;
        if(a.edge!=b.edge)return a.edge<b.edge;
        return a.alternative<b.alternative;
    });
    if(int(ranked.size())>budget)ranked.resize(budget);
    result.shortlisted=int(ranked.size());
    auto cache=messages(g,p,m);result.before=cache.likelihood;
    #pragma omp parallel for schedule(dynamic,1)
    for(size_t j=0;j<ranked.size();++j) {
        auto n=neighborhood(g,ranked[j].edge);
        auto base=fit_local(p,m,cache,n,0);auto candidate=fit_local(p,m,cache,n,ranked[j].alternative);
        candidate.baseline=base.likelihood;candidate.gain=candidate.likelihood-base.likelihood;ranked[j]=candidate;
    }
    cache=Messages{};
    std::sort(ranked.begin(),ranked.end(),[](const Candidate&a,const Candidate&b){
        if(a.gain!=b.gain)return a.gain>b.gain;
        if(a.edge!=b.edge)return a.edge<b.edge;
        return a.alternative<b.alternative;
    });result.tested=ranked;
    std::set<int> used;std::vector<Candidate> chosen;
    for(auto& c:ranked)if(c.gain>1e-4) {
        auto n=neighborhood(g,c.edge);std::vector<int> affected{n.u,n.v};affected.insert(affected.end(),n.node.begin(),n.node.end());
        bool conflict=false;for(int v:affected)if(used.count(v))conflict=true;
        if(!conflict){chosen.push_back(c);used.insert(affected.begin(),affected.end());}
    }
    Graph original=g;result.after=result.before;
    while(!chosen.empty()) {
        g=original;for(auto& c:chosen)apply_candidate(g,c);
        double score=messages(g,p,m,false).likelihood;
        if(score>result.before+1e-4){result.after=score;result.accepted=int(chosen.size());result.chosen=chosen;return result;}
        chosen.resize(chosen.size()/2);
    }
    g=original;return result;
}

}} // namespace rabbit_tree::site
