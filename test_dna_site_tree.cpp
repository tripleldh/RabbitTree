#include "dna_site_tree.h"
#include <iostream>
#include <random>

using namespace rabbit_tree::site;
static void close(double got,double expected,double tolerance,const char* what) {
    if(!std::isfinite(got) || std::abs(got-expected)>tolerance) {
        std::cerr<<what<<" got="<<std::setprecision(17)<<got<<" expected="<<expected<<"\n";
        throw std::runtime_error(what);
    }
}
// Independent enumeration over every internal ancestral state. No messages,
// scaling, spectral coefficients, pattern compression or tree pruning reused.
static double brute(const Graph& g,const Alignment& alignment,const Model& model) {
    std::vector<int> internal;
    for(size_t i=0;i<g.adj.size();++i)if(g.leaf[i]<0 && !g.adj[i].empty())internal.push_back(int(i));
    std::vector<int> parent(g.adj.size(),-1),order{g.root},assigned(g.adj.size());
    for(size_t i=0;i<order.size();++i)for(int e:g.adj[order[i]]) {
        int v=g.other(e,order[i]);if(v==parent[order[i]])continue;parent[v]=order[i];order.push_back(v);
    }
    double total=0;
    for(size_t site=0;site<alignment.columns;++site) {
        double mixture=0;
        for(int c=0;c<4;++c) {
            std::vector<Matrix> trans;for(auto e:g.edges)trans.push_back(model.transition(e.length,model.gamma_rates[c]));
            double sum=0;
            for(size_t assignment=0;assignment<(size_t(1)<<(2*internal.size()));++assignment) {
                size_t bits=assignment;for(int v:internal){assigned[v]=int(bits%4);bits/=4;}
                double value=model.pi[assigned[g.root]];
                for(size_t e=0;e<g.edges.size();++e) {
                    int u=g.edges[e].u,v=g.edges[e].v;if(parent[u]==v)std::swap(u,v);
                    if(g.leaf[v]<0)value*=trans[e][4*assigned[u]+assigned[v]];
                    else {unsigned mask=base_mask(alignment.sequences[g.leaf[v]][site]);double leaf=0;
                        for(int b=0;b<4;++b)if(mask&(1<<b))leaf+=trans[e][4*assigned[u]+b];value*=leaf;}
                }
                sum+=value;
            }mixture+=sum*.25;
        }total+=std::log(mixture);
    }return total;
}
int main() {
    try {
        omp_set_num_threads(2);
        Graph g;g.leaf={0,1,2,3,4,5,-1,-1,-1,-1};g.names={"a","b","c","d","e","f"};
        g.edges={{0,6,.02},{1,6,.1},{6,7,.03},{2,7,.15},{7,8,.04},{3,8,.11},{8,9,.05},{4,9,.1},{5,9,.13}};g.rebuild();
        Alignment a;a.names=g.names;std::mt19937 random(18493);const std::string bases="ACGTRN-";
        a.sequences.resize(6);
        for(auto& s:a.sequences)for(int j=0;j<31;++j)s+=bases[random()%bases.size()];a.columns=31;
        for(auto& s:a.sequences)s+="AAAA";a.columns+=4;
        auto p=Patterns::make(a);Model model({{.29,.18,.22,.31}},{{1.2,4.,.6,.8,3.2,1}},.7);
        auto cache=messages(g,p,model);
        close(cache.likelihood,brute(g,a,model),3e-5,"full likelihood vs ancestral enumeration");
        for(size_t e=0;e<g.edges.size();++e) {
            auto coef=edge_coefficients(g,p,model,cache,int(e));
            close(coef.score(g.edges[e].length),cache.likelihood,3e-5,"edge likelihood");
            Graph changed=g;changed.edges[e].length=.071;
            close(coef.score(.071),brute(changed,a,model),3e-5,"edge changed likelihood");
            double d,dd;coef.score(.071,&d,&dd);double h=1e-4;
            double second_only;coef.score(.071,nullptr,&second_only);
            close(second_only,dd,0,"second derivative without first derivative output");
            double first=(coef.score(.071+h)-coef.score(.071-h))/(2*h);
            double second=(coef.score(.071+h)+coef.score(.071-h)-2*coef.score(.071))/(h*h);
            close(d,first,2e-4,"edge derivative");close(dd,second,1e-2,"edge second derivative");
        }
        for(int edge:{2,4,6})for(int alternative=0;alternative<3;++alternative) {
            auto n=neighborhood(g,edge);Candidate c;c.edge=edge;c.alternative=alternative;c.lengths=n.lengths;
            for(int varying=0;varying<5;++varying) {
                auto coef=local_coefficients(p,model,cache,n,alternative,c.lengths,varying);
                auto candidate=c;candidate.lengths[varying]=.071;Graph changed=g;apply_candidate(changed,candidate);
                close(coef.score(.071),brute(changed,a,model),4e-5,"five-branch/NNI likelihood");
            }
            auto fitted=fit_local(p,model,cache,n,alternative);Graph changed=g;apply_candidate(changed,fitted);
            close(fitted.likelihood,brute(changed,a,model),5e-5,"fitted NNI full likelihood");
        }
        Graph fitted=g;double pass=branch_pass(fitted,p,model);
        if(pass+1e-6<cache.likelihood)throw std::runtime_error("Branch pass worsened likelihood");
        close(pass,brute(fitted,a,model),5e-5,"branch pass full recheck");
        auto round=nni_round(fitted,p,p,model,6);
        if(round.after+1e-6<round.before)throw std::runtime_error("NNI round worsened likelihood");
        close(round.after,brute(fitted,a,model),5e-5,"NNI round full recheck");
        omp_set_num_threads(1);auto one=messages(g,p,model);omp_set_num_threads(4);auto four=messages(g,p,model);
        close(one.likelihood,four.likelihood,0,"thread deterministic accumulation");
        if(one.value!=four.value || one.scale!=four.scale)throw std::runtime_error("Thread nondeterminism");
        // Reversibility makes the arbitrary internal root irrelevant.
        g.root=9;close(messages(g,p,model).likelihood,cache.likelihood,3e-5,"root invariance");
        std::cout<<"native site tree checks passed: enumeration, Gamma mixture, IUPAC, branch derivatives, both NNIs, all five branches, full recheck, threads, roots\n";
        return 0;
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
