// Experimental bounded F81 NNI. All four subtrees participate through pruning
// messages. No taxonomy/reference topology, quartet voting, or sample removal.
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include "marker_quartets.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cctype>
#include <cstdint>
#include <chrono>
#include <numeric>
#include <set>
#include <stdexcept>
#include <tuple>
#include <vector>
#include <omp.h>
namespace py=pybind11;
namespace {
constexpr double eps=1e-8;
struct Edge { int u,v; double e; };
struct Neighborhood {
    int edge,u,v; std::array<int,4> side,outer,dir;
    std::array<double,5> e;
};
struct Proposal { Neighborhood n; int topology=0; double gain=0; std::array<double,5> e; };
const int orderings[3][4]={{0,1,2,3},{0,2,1,3},{0,3,2,1}};

class Tree {
    int threads_,root_=0; size_t length_,nodes_;
    std::vector<int> leaf_,parent_,parent_edge_,order_;
    std::vector<std::vector<int>> adj_;
    std::vector<std::vector<uint8_t>> states_;
    std::vector<float> messages_;
    std::vector<double> site_scores_;
    std::vector<uint8_t> category_;
    bool categorical_;
    // Conditional means of four equal-probability Exp(1) bins. These are
    // fixed BEFORE evaluation, not weights fitted to any reference topology.
    const std::array<double,4> rates_={.1369537826446571,.4767518562354522,1.,2.386294361119891};
    std::array<double,4> pi_; double beta_;
    int other(int e,int u) const { return edges[e].u==u?edges[e].v:edges[e].u; }
    int direction(int e,int from) const { return 2*e+(edges[e].u==from?0:1); }
    float* msg(int d,size_t s) { return messages_.data()+(size_t(d)*length_+s)*4; }
    const float* msg(int d,size_t s) const { return messages_.data()+(size_t(d)*length_+s)*4; }
    double mean(const float* x) const { return pi_[0]*x[0]+pi_[1]*x[1]+pi_[2]*x[2]+pi_[3]*x[3]; }
public:
    std::vector<Edge> edges;
    Tree(const std::vector<std::string>& sequences,const std::vector<int>& leaf_nodes,
         const std::vector<std::tuple<int,int,double>>& input,const std::array<double,4>& pi,int threads,bool categorical)
         : threads_(threads),length_(sequences.empty()?0:sequences[0].size()),nodes_(leaf_nodes.size()),leaf_(leaf_nodes),categorical_(categorical),pi_(pi) {
        if (!length_||threads<1||nodes_<4||input.size()+1!=nodes_) throw std::invalid_argument("Invalid tree/alignment dimensions");
        double sum=0,squares=0;
        for (double x:pi) { if (!std::isfinite(x)||x<=0) throw std::invalid_argument("Positive finite base frequencies required"); sum+=x;squares+=x*x; }
        if (std::abs(sum-1)>1e-8 || squares>=1) throw std::invalid_argument("Invalid base frequencies");
        beta_=1/(1-squares);
        states_.resize(sequences.size());
        for (size_t i=0;i<sequences.size();++i) {
            if (sequences[i].size()!=length_) throw std::invalid_argument("Unequal alignment row lengths");
            for (unsigned char c:sequences[i]) {
                c=std::toupper(c); auto at=std::string("ACGT").find(c);
                if (at==std::string::npos && std::string("RYSWKMBDHVN-?.").find(c)==std::string::npos)
                    throw std::invalid_argument("Invalid DNA symbol");
                states_[i].push_back(at==std::string::npos?15:uint8_t(1<<at));
            }
        }
        std::vector<int> seen(sequences.size(),0);
        for (int i:leaf_) if (i>=0) {
            if (size_t(i)>=sequences.size() || seen[i]++) throw std::invalid_argument("Invalid or duplicate leaf index");
        }
        if (std::find(seen.begin(),seen.end(),0)!=seen.end()) throw std::invalid_argument("Missing alignment leaf");
        for (const auto& row:input) {
            auto [u,v,t]=row;
            if (u<0||v<0||size_t(u)>=nodes_||size_t(v)>=nodes_||u==v||!std::isfinite(t)) throw std::invalid_argument("Invalid edge");
            edges.push_back({u,v,std::clamp(std::exp(-beta_*std::max(0.,t)),eps,1-eps)});
        }
        rebuild(); messages_.resize(edges.size()*2*length_*4);category_.assign(length_,2);
    }
    void rebuild() {
        adj_.assign(nodes_,{});
        for (size_t e=0;e<edges.size();++e) { adj_[edges[e].u].push_back(e);adj_[edges[e].v].push_back(e); }
        for (size_t u=0;u<nodes_;++u) {
            if (leaf_[u]>=0 ? adj_[u].size()!=1 : adj_[u].size()<3)
                throw std::invalid_argument("Require an unrooted tree with degree-one leaves and internal degree at least three");
            if (leaf_[u]<0) root_=u;
        }
        parent_.assign(nodes_,-1);parent_edge_.assign(nodes_,-1);order_={root_};parent_[root_]=root_;
        for (size_t at=0;at<order_.size();++at) {
            int u=order_[at];
            for (int e:adj_[u]) {
                int v=other(e,u); if (v==parent_[u]) continue;
                if (parent_[v]!=-1) throw std::invalid_argument("Cycle in tree");
                parent_[v]=u;parent_edge_[v]=e;order_.push_back(v);
            }
        }
        if (order_.size()!=nodes_) throw std::invalid_argument("Disconnected tree");
    }
    double messages() {
        std::vector<double> site_ll(length_);
        std::vector<std::array<double,4>> powers(edges.size());
        for (size_t e=0;e<edges.size();++e) for (int c=0;c<4;++c) powers[e][c]=std::pow(edges[e].e,rates_[c]);
        constexpr size_t block=32;
        #pragma omp parallel for schedule(dynamic,1) num_threads(threads_)
        for (size_t begin=0;begin<length_;begin+=block) {
            size_t count=std::min(block,length_-begin);
            // Scale factors need only a block-local lifetime. Normalized
            // directional messages are shared for subsequent edge scoring.
            std::vector<double> scales(edges.size()*2*count,0);
            auto combine=[&](int u,int excluded,bool up) {
                int out=direction(excluded,u);
                for (size_t k=0;k<count;++k) {
                    size_t s=begin+k; float* target=msg(out,s);
                    if (leaf_[u]>=0) {
                        for (int b=0;b<4;++b) target[b]=bool(states_[leaf_[u]][s]&(1<<b));
                        continue;
                    }
                    double value[4]={1,1,1,1},scale=0;
                    for (int e:adj_[u]) if (e!=excluded) {
                        int d=direction(e,other(e,u));const float* x=msg(d,s);
                        double factor=powers[e][category_[s]],common=(1-factor)*mean(x);
                        for (int b=0;b<4;++b) value[b]*=factor*x[b]+common;
                        if (up) scale+=scales[size_t(d)*count+k];
                        // Placement can leave high-degree polytomies. Scale
                        // their products incrementally, without inventing a
                        // binary resolution or changing binary-tree arithmetic.
                        if (adj_[u].size()>3) {
                            double norm=*std::max_element(value,value+4);
                            for (double& x:value) x/=norm;
                            if (up) scale+=std::log(norm);
                        }
                    }
                    double maximum=*std::max_element(value,value+4);
                    for (int b=0;b<4;++b) target[b]=float(value[b]/maximum);
                    if (up) scales[size_t(out)*count+k]=scale+std::log(maximum);
                }
            };
            for (auto it=order_.rbegin();it!=order_.rend();++it) if (*it!=root_) combine(*it,parent_edge_[*it],true);
            for (size_t k=0;k<count;++k) {
                size_t s=begin+k; double value[4]={1,1,1,1},scale=0;
                for (int e:adj_[root_]) {
                    int d=direction(e,other(e,root_));const float* x=msg(d,s);
                    double factor=powers[e][category_[s]],common=(1-factor)*mean(x);
                    for (int b=0;b<4;++b) value[b]*=factor*x[b]+common;
                    scale+=scales[size_t(d)*count+k];
                    if (adj_[root_].size()>3) {
                        double norm=*std::max_element(value,value+4);
                        for (double& x:value) x/=norm;
                        scale+=std::log(norm);
                    }
                }
                site_ll[s]=scale+std::log(pi_[0]*value[0]+pi_[1]*value[1]+pi_[2]*value[2]+pi_[3]*value[3]);
            }
            for (int u:order_) for (int e:adj_[u]) if (other(e,u)!=parent_[u]) combine(u,e,false);
        }
        site_scores_=std::move(site_ll);
        return std::accumulate(site_scores_.begin(),site_scores_.end(),0.);
    }
    void choose_rates() {
        std::vector<uint8_t> best(length_,2);
        std::vector<double> score(length_,-INFINITY);
        for (int c=0;c<4;++c) {
            std::fill(category_.begin(),category_.end(),c);messages();
            for (size_t s=0;s<length_;++s) if (site_scores_[s]>score[s]) {score[s]=site_scores_[s];best[s]=c;}
        }
        category_=std::move(best);
    }
    std::vector<Neighborhood> neighborhoods() const {
        std::vector<Neighborhood> result;
        for (size_t e=0;e<edges.size();++e) {
            int u=edges[e].u,v=edges[e].v;
            if (leaf_[u]>=0||leaf_[v]>=0) continue;
            // NNI's two alternatives exist only around binary endpoints.
            // Unresolved nodes remain unresolved; their full subtrees still
            // contribute likelihood messages to eligible neighboring moves.
            if (adj_[u].size()!=3||adj_[v].size()!=3) continue;
            Neighborhood n;n.edge=e;n.u=u;n.v=v;n.e[4]=edges[e].e;int k=0;
            for (int x:{u,v}) for (int side:adj_[x]) if (side!=int(e)) {
                n.side[k]=side;n.outer[k]=other(side,x);n.dir[k]=direction(side,n.outer[k]);n.e[k]=edges[side].e;++k;
            }
            result.push_back(n);
        }
        return result;
    }
    void coefficients(const Neighborhood& n,int topology,const std::array<double,5>& e,int variable,
                      std::vector<double>& a,std::vector<double>& b) const {
        a.resize(length_);b.resize(length_);const int* p=orderings[topology];
        double powers[5][4];for (int i=0;i<5;++i) for (int c=0;c<4;++c) powers[i][c]=std::pow(e[i],rates_[c]);
        for (size_t s=0;s<length_;++s) {
            double z[4][4],delta[4]={0,0,0,0};
            for (int i=0;i<4;++i) {
                const float* x=msg(n.dir[i],s);double avg=mean(x);
                for (int state=0;state<4;++state) {
                    double factor=powers[i][category_[s]];
                    z[i][state]=i==variable?avg:factor*x[state]+(1-factor)*avg;
                    if (i==variable) delta[state]=x[state]-avg;
                }
            }
            auto likelihood=[&]() {
                double sx=0,sy=0,joint=0;
                for (int state=0;state<4;++state) {
                    double x=z[p[0]][state]*z[p[1]][state],y=z[p[2]][state]*z[p[3]][state];
                    sx+=pi_[state]*x;sy+=pi_[state]*y;joint+=pi_[state]*x*y;
                }
                return std::array<double,2>{sx*sy,joint};
            };
            auto x=likelihood();
            if (variable==4) { a[s]=x[0];b[s]=x[1]-x[0]; }
            else {
                double factor=powers[4][category_[s]];
                a[s]=(1-factor)*x[0]+factor*x[1];
                for (int state=0;state<4;++state) z[variable][state]+=delta[state];
                auto y=likelihood();b[s]=(1-factor)*y[0]+factor*y[1]-a[s];
            }
        }
    }
    double optimize(const std::vector<double>& a,const std::vector<double>& b,double value) const {
        if (categorical_) {
            // With different rates, the single-rate concavity in e no
            // longer applies. A bounded coarse bracket + golden search
            // retains the original parameter as an explicit candidate.
            auto score=[&](double t) {
                double powers[4];for (int c=0;c<4;++c) powers[c]=std::exp(-t*rates_[c]);
                double sum=0;for (size_t s=0;s<a.size();++s) sum+=std::log(std::max(1e-300,a[s]+b[s]*powers[category_[s]]));return sum;
            };
            std::vector<double> grid={-std::log(1-eps),.005,.02,.08,.25,.75,2,5,12,-std::log(eps),-std::log(value)};
            std::sort(grid.begin(),grid.end());grid.erase(std::unique(grid.begin(),grid.end()),grid.end());
            size_t best=0;double best_score=-INFINITY;
            for (size_t k=0;k<grid.size();++k) {double s=score(grid[k]);if (s>best_score) {best=k;best_score=s;}}
            double best_t=grid[best],lo=grid[best?best-1:0],hi=grid[std::min(best+1,grid.size()-1)];
            constexpr double ratio=.6180339887498949;
            double x=hi-ratio*(hi-lo),y=lo+ratio*(hi-lo),fx=score(x),fy=score(y);
            for (int step=0;step<12;++step) {
                if (fx>best_score) {best_t=x;best_score=fx;}if (fy>best_score) {best_t=y;best_score=fy;}
                if (fx>fy) {hi=y;y=x;fy=fx;x=hi-ratio*(hi-lo);fx=score(x);}
                else {lo=x;x=y;fx=fy;y=lo+ratio*(hi-lo);fy=score(y);}
            }
            return std::clamp(std::exp(-best_t),eps,1-eps);
        }
        double low=eps,high=1-eps;value=std::clamp(value,low,high);
        for (int step=0;step<18;++step) {
            double gradient=0,curvature=0;
            for (size_t s=0;s<a.size();++s) {
                double ratio=b[s]/std::max(1e-300,a[s]+value*b[s]);gradient+=ratio;curvature+=ratio*ratio;
            }
            if (curvature<1e-20 || std::abs(gradient)<1e-8) break;
            if (gradient>0) low=value;else high=value;
            double next=value+gradient/curvature;
            if (next<=low || next>=high) next=(low+high)/2;
            if (high-low<1e-7) {value=next;break;}
            value=next;
        }
        return value;
    }
    double fit(const Neighborhood& n,int topology,std::array<double,5>& e,bool all) const {
        std::vector<double> a,b;
        // Give each alternative its OWN fitted central edge before adjusting
        // pendant edges. Otherwise the old topology's short center can make
        // a new split escape by saturating its outer edges instead.
        coefficients(n,topology,e,4,a,b);e[4]=optimize(a,b,e[4]);
        if (all) for (int sweep=0;sweep<2;++sweep) for (int k=0;k<5;++k) {
            coefficients(n,topology,e,k,a,b);e[k]=optimize(a,b,e[k]);
        }
        coefficients(n,topology,e,4,a,b);e[4]=optimize(a,b,e[4]);
        double powers[4];for (int c=0;c<4;++c) powers[c]=std::pow(e[4],rates_[c]);
        double score=0;for (size_t s=0;s<length_;++s) score+=std::log(std::max(1e-300,a[s]+powers[category_[s]]*b[s]));
        return score;
    }
    void apply(const Proposal& p) {
        int b=p.n.side[1],c=p.n.side[p.topology==1?2:3];
        auto move=[&](int e,int from,int to) { if (edges[e].u==from) edges[e].u=to;else if (edges[e].v==from) edges[e].v=to;else throw std::logic_error("Conflicting NNI batch"); };
        move(b,p.n.u,p.n.v);move(c,p.n.v,p.n.u);
        for (int i=0;i<4;++i) edges[p.n.side[i]].e=p.e[i];edges[p.n.edge].e=p.e[4];
    }
    // A deliberately single-round experiment: group A alone proposes and fits
    // candidates. Group B only scores the frozen original/candidate pair at
    // those fitted parameters; it never chooses an alternative or fits a
    // nuisance parameter. The full-data starting tree is shared by both arms,
    // so this is conditional marker validation, not independent-data CV.
    py::dict crosscheck(Tree& check,const std::vector<int>& marker,int marker_count,int budget) {
        if (categorical_||check.categorical_||budget<1||marker_count<2||marker.size()!=check.length_)
            throw std::invalid_argument("Single-rate F81, positive budget and at least two checking markers required");
        for (int m:marker) if (m<0||m>=marker_count) throw std::invalid_argument("Invalid checking marker index");
        if (leaf_!=check.leaf_||edges.size()!=check.edges.size()) throw std::invalid_argument("Incompatible trees");
        using Clock=std::chrono::steady_clock;
        auto start=Clock::now();auto seconds=[&](){return std::chrono::duration<double>(Clock::now()-start).count();};
        struct Trial { Proposal p;std::array<double,5> base;double check_gain=0;int positive=0,negative=0;std::vector<double> by_marker; };
        double initial,initial_check,propose_seconds,check_seconds;
        auto all=neighborhoods();std::vector<Trial> trials(all.size());
        {
            py::gil_scoped_release release;
            initial=messages();
            #pragma omp parallel for schedule(dynamic,1) num_threads(threads_)
            for (size_t i=0;i<all.size();++i) {
                auto n=all[i];std::array<double,3> scores;
                for (int t=0;t<3;++t) {auto e=n.e;scores[t]=fit(n,t,e,false);}
                int best=scores[1]>scores[2]?1:2;trials[i].p={n,best,scores[best]-scores[0],n.e};
            }
            std::stable_sort(trials.begin(),trials.end(),[](const auto& a,const auto& b){return a.p.gain>b.p.gain;});
            trials.resize(std::min(trials.size(),size_t(budget)));
            #pragma omp parallel for schedule(dynamic,1) num_threads(threads_)
            for (size_t i=0;i<trials.size();++i) {
                auto& x=trials[i];std::array<double,3> scores;std::array<std::array<double,5>,3> fitted;
                for (int t=0;t<3;++t) {fitted[t]=x.p.n.e;scores[t]=fit(x.p.n,t,fitted[t],true);}
                int best=scores[1]>scores[2]?1:2;
                x.p.topology=best;x.p.gain=scores[best]-scores[0];x.p.e=fitted[best];x.base=fitted[0];
            }
            std::stable_sort(trials.begin(),trials.end(),[](const auto& a,const auto& b){return a.p.gain>b.p.gain;});
            propose_seconds=seconds();
            initial_check=check.messages();
            #pragma omp parallel for schedule(dynamic,1) num_threads(threads_)
            for (size_t i=0;i<trials.size();++i) {
                auto& x=trials[i];std::vector<double> a0,b0,a1,b1;
                check.coefficients(x.p.n,0,x.base,4,a0,b0);
                check.coefficients(x.p.n,x.p.topology,x.p.e,4,a1,b1);
                x.by_marker.assign(marker_count,0);
                for (size_t s=0;s<marker.size();++s) {
                    double delta=std::log(std::max(1e-300,a1[s]+x.p.e[4]*b1[s]))
                                -std::log(std::max(1e-300,a0[s]+x.base[4]*b0[s]));
                    x.by_marker[marker[s]]+=delta;
                }
                for (double d:x.by_marker) {x.check_gain+=d;x.positive+=d>1e-6;x.negative+=d< -1e-6;}
            }
            check_seconds=seconds()-propose_seconds;
        }
        auto original=edges;py::dict arms;
        for (int verified=0;verified<2;++verified) {
            auto phase_start=seconds();std::vector<size_t> compatible,selected_ids;
            size_t local_pass=0;double final=initial,final_check=initial_check;
            {
                py::gil_scoped_release release;std::vector<bool> used(nodes_,false);
                for (size_t i=0;i<trials.size();++i) {
                    const auto& x=trials[i];const auto& p=x.p;
                    if (!(p.gain>1. && p.gain+x.check_gain>1.)) continue;
                    if (verified && !(x.check_gain>1. && x.positive>=2 && x.positive>x.negative)) continue;
                    ++local_pass;
                    bool conflict=used[p.n.u]||used[p.n.v];for(int u:p.n.outer) conflict=conflict||used[u];
                    if(conflict)continue;
                    used[p.n.u]=used[p.n.v]=true;for(int u:p.n.outer)used[u]=true;compatible.push_back(i);
                }
                size_t count=compatible.size();
                while(count) {
                    edges=original;check.edges=original;
                    for(size_t j=0;j<count;++j){apply(trials[compatible[j]].p);check.apply(trials[compatible[j]].p);}
                    rebuild();check.rebuild();final=messages();final_check=check.messages();
                    bool improves=final+final_check>initial+initial_check+1e-4;
                    if(verified)improves=improves&&final>initial+1e-4&&final_check>initial_check+1e-4;
                    if(improves){selected_ids.assign(compatible.begin(),compatible.begin()+count);break;}
                    count/=2;
                }
                if(!count){edges=original;check.edges=original;rebuild();check.rebuild();final=initial;final_check=initial_check;}
            }
            std::vector<std::tuple<int,int,double>> output;
            for(const auto& e:edges)output.emplace_back(e.u,e.v,-std::log(e.e)/beta_);
            py::dict arm;arm["edges"]=output;arm["accepted_candidate_ids"]=selected_ids;
            arm["locally_passing_candidates"]=local_pass;arm["compatible_candidates"]=compatible.size();
            arm["accepted_nni"]=selected_ids.size();arm["initial_propose_ll"]=initial;arm["final_propose_ll"]=final;
            arm["initial_check_ll"]=initial_check;arm["final_check_ll"]=final_check;
            arm["selection_and_full_likelihood_check_seconds"]=seconds()-phase_start;
            arms[verified?"marker_checked":"pooled_score"]=arm;
        }
        py::list evidence;
        for(size_t i=0;i<trials.size();++i){
            const auto& x=trials[i];py::dict row;
            row["candidate_id"]=i;row["edge_id"]=x.p.n.edge;row["alternative"]=x.p.topology;
            row["propose_gain"]=x.p.gain;row["check_gain"]=x.check_gain;row["check_marker_gains"]=x.by_marker;
            row["check_positive_markers"]=x.positive;row["check_negative_markers"]=x.negative;evidence.append(row);
        }
        py::dict result;result["arms"]=arms;result["candidates"]=evidence;result["inspected_edges"]=all.size();
        result["proposal_seconds"]=propose_seconds;result["checking_seconds"]=check_seconds;result["seconds"]=seconds();
        result["propose_columns"]=length_;result["check_columns"]=check.length_;result["check_markers"]=marker_count;
        result["messages_bytes"]=messages_.size()*sizeof(float)+check.messages_.size()*sizeof(float);
        result["model"]="F81, single rate, base frequencies fitted on proposal markers only";
        result["validation"]="Single round, fixed candidates and fitted parameters from proposal markers; conditional on full-data DNJ start";
        return result;
    }
    // Optional single-round short-SPR experiment. Existing refine/crosscheck
    // APIs and RabbitTree defaults are unchanged.
    #include "marker_spr_impl.h"
    #include "marker_pooled_impl.h"
    #include "marker_scope_impl.h"
    #include "marker_nominate_impl.h"
    py::dict refine(int rounds,int budget) {
        if (rounds<0||budget<1) throw std::invalid_argument("Nonnegative rounds, positive candidate budget required");
        py::list history;double initial,score;size_t accepted=0;
        {
            py::gil_scoped_release release;if (categorical_) choose_rates();initial=score=messages();
        }
        for (int round=0;round<rounds;++round) {
            auto all=neighborhoods();std::vector<Proposal> proposals(all.size());
            double before=score;size_t shortlisted=0,selected=0;
            {
                py::gil_scoped_release release;
                // All internal edges are inspected, not only disagreement
                // between two old trees. Central-edge fitting ranks a bounded
                // shortlist; five local branches are then fitted separately
                // under all THREE topologies on identical site evidence.
                #pragma omp parallel for schedule(dynamic,1) num_threads(threads_)
                for (size_t i=0;i<all.size();++i) {
                    auto n=all[i];std::array<double,3> scores;
                    for (int t=0;t<3;++t) { auto e=n.e;scores[t]=fit(n,t,e,false); }
                    int best=scores[1]>scores[2]?1:2;
                    proposals[i]={n,best,scores[best]-scores[0],n.e};
                }
                std::stable_sort(proposals.begin(),proposals.end(),[](const auto& a,const auto& b){return a.gain>b.gain;});
                proposals.resize(std::min(proposals.size(),size_t(budget)));shortlisted=proposals.size();
                #pragma omp parallel for schedule(dynamic,1) num_threads(threads_)
                for (size_t i=0;i<proposals.size();++i) {
                    auto& p=proposals[i];std::array<double,3> scores;std::array<std::array<double,5>,3> parameters;
                    for (int t=0;t<3;++t) {parameters[t]=p.n.e;scores[t]=fit(p.n,t,parameters[t],true);}
                    p.topology=scores[1]>scores[2]?1:2;p.gain=scores[p.topology]-scores[0];p.e=parameters[p.topology];
                }
                std::stable_sort(proposals.begin(),proposals.end(),[](const auto& a,const auto& b){return a.gain>b.gain;});
                std::vector<Proposal> compatible;std::vector<bool> used(nodes_,false);
                for (const auto& p:proposals) {
                    if (!(p.gain>1.0)) continue; // Avoid numerical near-ties; not a support probability.
                    bool conflict=used[p.n.u]||used[p.n.v];for (int v:p.n.outer) conflict=conflict||used[v];
                    if (conflict) continue;
                    used[p.n.u]=used[p.n.v]=true;for (int v:p.n.outer) used[v]=true;compatible.push_back(p);
                }
                auto old_edges=edges;selected=compatible.size();
                // Distant simultaneous moves can still interact. Re-evaluate
                // full-tree likelihood and roll back/halve an unsuccessful
                // batch. No stale local gain is accepted as a global proof.
                while (selected) {
                    edges=old_edges;for (size_t i=0;i<selected;++i) apply(compatible[i]);rebuild();
                    double trial=messages();
                    if (trial>score+1e-4) {score=trial;break;}
                    selected/=2;
                }
                if (!selected) {edges=old_edges;rebuild();score=messages();}
                accepted+=selected;
            }
            py::dict h;h["round"]=round;h["inspected_edges"]=all.size();h["shortlisted"]=shortlisted;
            h["accepted_nni"]=selected;h["before_log_likelihood"]=before;h["after_log_likelihood"]=score;history.append(h);
            if (!selected) break;
        }
        std::vector<std::tuple<int,int,double>> result;
        for (const auto& e:edges) result.emplace_back(e.u,e.v,-std::log(e.e)/beta_);
        py::dict d;d["edges"]=result;d["history"]=history;d["initial_log_likelihood"]=initial;d["final_log_likelihood"]=score;
        std::array<size_t,4> counts={0,0,0,0};for (auto c:category_) ++counts[c];
        d["accepted_nni"]=accepted;d["model"]=categorical_?"F81+CAT4, fixed rate grid, site classes fitted ONCE on initial tree":"F81, single rate, empirical base frequencies";
        d["rate_category_counts"]=counts;d["rate_grid"]=rates_;d["messages_bytes"]=messages_.size()*sizeof(float);return d;
    }
};
py::dict refine(const std::vector<std::string>& sequences,const std::vector<int>& leaves,
        const std::vector<std::tuple<int,int,double>>& edges,const std::array<double,4>& pi,int threads,int rounds,int budget,bool categorical) {
    Tree tree(sequences,leaves,edges,pi,threads,categorical);return tree.refine(rounds,budget);
}
py::dict crosscheck(const std::vector<std::string>& propose_sequences,const std::vector<std::string>& check_sequences,
        const std::vector<int>& leaves,const std::vector<std::tuple<int,int,double>>& edges,
        const std::array<double,4>& pi,const std::vector<int>& check_marker_ids,int check_marker_count,int threads,int budget) {
    if(propose_sequences.size()!=check_sequences.size())throw std::invalid_argument("Same leaf set required");
    Tree propose(propose_sequences,leaves,edges,pi,threads,false),check(check_sequences,leaves,edges,pi,threads,false);
    return propose.crosscheck(check,check_marker_ids,check_marker_count,budget);
}
py::dict short_spr(const std::vector<std::string>& sequences,const std::vector<int>& leaves,
        const std::vector<std::tuple<int,int,double>>& edges,const std::array<double,4>& pi,
        int threads,int budget,int radius,bool enable_spr) {
    Tree tree(sequences,leaves,edges,pi,threads,false);
    return tree.short_spr(budget,radius,enable_spr);
}
py::dict pooled_fixed(const std::vector<std::string>& propose,const std::vector<std::string>& check,
        const std::vector<int>& leaves,const std::vector<std::tuple<int,int,double>>& edges,
        const std::array<double,4>& pi,const std::vector<std::array<int,4>>& candidates,
        const std::vector<int>& marker_ids,int marker_count,int threads) {
    if(propose.size()!=check.size())throw std::invalid_argument("Same leaf set required");
    Tree a(propose,leaves,edges,pi,threads,false),b(check,leaves,edges,pi,threads,false);
    return a.pooled_fixed(b,candidates,marker_ids,marker_count);
}
py::dict scope_fixed(const std::vector<std::string>& propose,const std::vector<std::string>& check,
        const std::vector<int>& leaves,const std::vector<std::tuple<int,int,double>>& edges,
        const std::array<double,4>& pi,const std::vector<std::array<int,4>>& candidates,
        const std::vector<std::vector<int>>& components,int sweeps,int threads) {
    if(propose.size()!=check.size())throw std::invalid_argument("Same leaf set required");
    Tree a(propose,leaves,edges,pi,threads,false),b(check,leaves,edges,pi,threads,false);
    return a.scope_fixed(b,candidates,components,sweeps);
}
py::dict nominate_nni(const std::vector<std::string>& sequences,const std::vector<int>& leaves,
        const std::vector<std::tuple<int,int,double>>& edges,const std::array<double,4>& pi,
        int threads,int legacy_budget) {
    Tree tree(sequences,leaves,edges,pi,threads,false);return tree.nominate_nni(legacy_budget);
}
py::dict nominate_spr(const std::vector<std::string>& sequences,const std::vector<int>& leaves,
        const std::vector<std::tuple<int,int,double>>& edges,const std::array<double,4>& pi,
        int threads,int budget,int radius) {
    Tree tree(sequences,leaves,edges,pi,threads,false);return tree.short_spr(budget,radius,true,true);
}
}
PYBIND11_MODULE(_marker_refine,m) {
    m.def("marker_quartet_scores", &marker_quartets::scores, py::arg("leaves"), py::arg("offsets"),
          py::arg("children"), py::arg("tip_weights"), py::arg("contract"), py::arg("colors"), py::arg("threads"));
    m.def("refine",&refine,py::arg("sequences"),py::arg("leaves"),py::arg("edges"),py::arg("frequencies"),
        py::arg("threads")=1,py::arg("rounds")=2,py::arg("candidate_budget")=64,py::arg("categorical_rates")=false);
    m.def("crosscheck",&crosscheck,py::arg("propose_sequences"),py::arg("check_sequences"),py::arg("leaves"),
        py::arg("edges"),py::arg("frequencies"),py::arg("check_marker_ids"),py::arg("check_marker_count"),
        py::arg("threads")=1,py::arg("candidate_budget")=64);
    m.def("short_spr",&short_spr,py::arg("sequences"),py::arg("leaves"),py::arg("edges"),
        py::arg("frequencies"),py::arg("threads")=1,py::arg("candidate_budget")=64,
        py::arg("radius")=3,py::arg("enable_spr")=true);
    m.def("pooled_fixed",&pooled_fixed,py::arg("propose_sequences"),py::arg("check_sequences"),
        py::arg("leaves"),py::arg("edges"),py::arg("frequencies"),py::arg("candidates"),
        py::arg("check_marker_ids"),py::arg("check_marker_count"),py::arg("threads")=1);
    m.def("scope_fixed",&scope_fixed,py::arg("propose_sequences"),py::arg("check_sequences"),
        py::arg("leaves"),py::arg("edges"),py::arg("frequencies"),py::arg("candidates"),
        py::arg("components"),py::arg("sweeps")=2,py::arg("threads")=1);
    m.def("nominate_nni",&nominate_nni,py::arg("sequences"),py::arg("leaves"),py::arg("edges"),
        py::arg("frequencies"),py::arg("threads")=1,py::arg("legacy_budget")=0);
    m.def("nominate_spr",&nominate_spr,py::arg("sequences"),py::arg("leaves"),py::arg("edges"),
        py::arg("frequencies"),py::arg("threads")=1,py::arg("candidate_budget")=64,py::arg("radius")=3);
}
