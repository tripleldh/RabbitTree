#pragma once

// Optional DNA-driven resolution of existing multifurcations. Every existing
// split and leaf is retained. No sketch grouping, backbone choice, or resolved
// connection is changed here. This is an input adapter for binary-only search,
// not evidence that zero-length resolutions are supported branches.
#include "placement.h"
#include <set>

namespace rabbit_tree {

struct ResolutionEdge { int u, v; double length; };

// Exact-Q neighbor joining for a small matrix of incident clades. No row
// approximation or reference topology is used; negative reduced distances are
// retained during NJ and only emitted branch lengths are clipped to zero.
inline std::vector<ResolutionEdge> resolution_nj(const std::vector<double>& input, size_t n) {
    if (n<3 || input.size()!=n*n) throw std::invalid_argument("At least three NJ clades required");
    const size_t capacity=2*n;
    std::vector<double> d(capacity*capacity), sums(capacity);
    for (size_t i=0;i<n;++i) for(size_t j=0;j<n;++j) {
        const double x=input[i*n+j];
        if(!std::isfinite(x)||x<0||x!=input[j*n+i]||(i==j&&x!=0))
            throw std::invalid_argument("Finite symmetric nonnegative clade distances required");
        d[i*capacity+j]=x;
    }
    auto at=[&](int i,int j)->double& {return d[size_t(i)*capacity+j];};
    std::vector<int> active(n);std::iota(active.begin(),active.end(),0);
    std::vector<ResolutionEdge> edges;int next=int(n);
    while(active.size()>3) {
        const size_t count=active.size();
        for(int i:active){sums[i]=0;for(int j:active)sums[i]+=at(i,j);}
        double best=std::numeric_limits<double>::infinity();size_t ai=0,bi=1;
        for(size_t a=0;a<count;++a)for(size_t b=a+1;b<count;++b){
            int i=active[a],j=active[b];double q=(count-2)*at(i,j)-sums[i]-sums[j];
            if(q<best){best=q;ai=a;bi=b;}
        }
        const int i=active[ai],j=active[bi],u=next++;
        double li=.5*(at(i,j)+(sums[i]-sums[j])/(count-2));
        edges.push_back({u,i,std::max(0.,li)});
        edges.push_back({u,j,std::max(0.,at(i,j)-li)});
        for(int k:active)if(k!=i&&k!=j)at(u,k)=at(k,u)=.5*(at(i,k)+at(j,k)-at(i,j));
        active.erase(active.begin()+bi);active.erase(active.begin()+ai);active.push_back(u);
    }
    const int u=next;
    for(size_t k=0;k<3;++k){int a=active[k],b=active[(k+1)%3],c=active[(k+2)%3];
        edges.push_back({u,a,std::max(0.,.5*(at(a,b)+at(a,c)-at(b,c)))});
    }
    return edges;
}

struct ResolutionStats {
    size_t polytomies=0, added_internal_nodes=0, added_zero_length_edges=0;
    size_t cross_clade_pairs=0, maximum_degree=0;
};

template<class Distance>
BackboneTree resolve_dna_polytomies(const BackboneTree& input,
                                  const std::vector<std::string>& labels,
                                  Distance distance, ResolutionStats& stats) {
    if(labels.size()<3 || input.tips.size()!=labels.size())
        throw std::invalid_argument("Complete leaf set required");
    struct Arc {int u,v;double length;bool alive=true;};
    std::vector<Arc> edges;
    std::vector<std::vector<int>> adj(input.nodes.size());
    std::vector<std::string> names;for(const auto& x:input.nodes)names.push_back(x.children.empty()?x.name:"");
    std::map<std::string,size_t> lookup;
    for(size_t i=0;i<labels.size();++i)if(!lookup.emplace(labels[i],i).second || !input.tips.count(labels[i]))
        throw std::invalid_argument("Missing or duplicate DNA leaf");
    auto add=[&](int u,int v,double length){int e=int(edges.size());edges.push_back({u,v,length,true});adj[u].push_back(e);adj[v].push_back(e);};
    for(size_t i=0;i<input.nodes.size();++i)if(input.nodes[i].parent>=0)
        add(input.nodes[i].parent,int(i),input.nodes[i].length);
    auto live=[&](int u){std::vector<int> out;for(int e:adj[u])if(edges[e].alive)out.push_back(e);return out;};
    auto other=[&](int e,int u){return edges[e].u==u?edges[e].v:edges[e].u;};
    // Suppress serialization roots/unifurcations, retaining their metric.
    for(size_t u=0;u<adj.size();++u)if(names[u].empty()){
        auto es=live(int(u));if(es.size()==2){
            int a=other(es[0],int(u)),b=other(es[1],int(u));
            double length=edges[es[0]].length+edges[es[1]].length;
            edges[es[0]].alive=edges[es[1]].alive=false;add(a,b,length);
        }
    }
    const size_t original_nodes=adj.size();
    for(size_t u=0;u<original_nodes;++u){
        const auto incident=live(int(u));const size_t degree=incident.size();
        if(degree<=3)continue;
        ++stats.polytomies;stats.maximum_degree=std::max(stats.maximum_degree,degree);
        std::vector<int> neighbors;std::vector<double> old_lengths;
        std::vector<std::vector<size_t>> clades(degree);
        for(size_t k=0;k<degree;++k){
            int v=other(incident[k],int(u));neighbors.push_back(v);old_lengths.push_back(edges[incident[k]].length);
            std::vector<std::pair<int,int>> stack{{v,int(u)}};
            while(!stack.empty()){
                auto [x,parent]=stack.back();stack.pop_back();
                if(!names[x].empty())clades[k].push_back(lookup.at(names[x]));
                for(int e:live(x)){int y=other(e,x);if(y!=parent)stack.emplace_back(y,x);}
            }
            if(clades[k].empty())throw std::runtime_error("Empty incident clade");
        }
        std::vector<double> matrix(degree*degree,0.);
        for(size_t a=0;a<degree;++a)for(size_t b=0;b<a;++b){
            long double total=0;
            for(size_t i:clades[a])for(size_t j:clades[b]){
                double x=distance(i,j);
                if(!std::isfinite(x)||x<0)throw std::invalid_argument("Invalid DNA distance");
                total+=x;++stats.cross_clade_pairs;
            }
            matrix[a*degree+b]=matrix[b*degree+a]=double(total/(clades[a].size()*clades[b].size()));
        }
        const auto local=resolution_nj(matrix,degree);
        std::vector<int> map(2*degree,-1);map[degree]=int(u);
        for(const auto& e:local)for(int v:{e.u,e.v})if(v>=int(degree)&&map[v]<0){
            map[v]=int(adj.size());adj.emplace_back();names.emplace_back();++stats.added_internal_nodes;
        }
        for(int e:incident)edges[e].alive=false;
        for(auto e:local){
            if(e.v>=int(degree)&&e.u>=int(degree)){
                add(map[e.u],map[e.v],e.length);
                stats.added_zero_length_edges+=e.length==0.;
            }else{
                if(e.u<int(degree))std::swap(e.u,e.v);
                // Preserve the old branch to the entire incident subtree.
                add(map[e.u],neighbors[e.v],old_lengths[e.v]);
            }
        }
    }
    int root=-1;for(size_t u=0;u<adj.size();++u)if(names[u].empty()&&!live(int(u)).empty()){root=int(u);break;}
    if(root<0)throw std::runtime_error("Missing unrooted tree root");
    BackboneTree result;
    struct Visit {int u,parent,output_parent;double length;};
    std::vector<Visit> stack{{root,-1,-1,0.}};std::vector<bool> seen(adj.size());
    while(!stack.empty()){
        auto v=stack.back();stack.pop_back();
        if(seen[v.u])throw std::runtime_error("Cycle in resolved tree");
        seen[v.u]=true;
        const auto es=live(v.u);
        if(es.size()!=(names[v.u].empty()?3:1))throw std::runtime_error("Unresolved degree in output");
        int out=result.add_node(v.output_parent,names[v.u],v.length);
        if(!names[v.u].empty())result.tips.emplace(names[v.u],out);
        for(auto it=es.rbegin();it!=es.rend();++it){int w=other(*it,v.u);
            if(w!=v.parent)stack.push_back({w,v.u,out,edges[*it].length});
        }
    }
    if(result.tips.size()!=labels.size())throw std::runtime_error("Lost leaf during resolution");
    return result;
}

} // namespace rabbit_tree
