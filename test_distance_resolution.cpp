#include "distance_resolution.h"
#include <filesystem>
#include <iostream>

using namespace rabbit_tree;
namespace fs=std::filesystem;
void require(bool x,const char* message){if(!x)throw std::runtime_error(message);}
BackboneTree read_text(const fs::path& p,const std::string& value){std::ofstream(p)<<value;return BackboneTree::read(p.string());}
std::set<uint64_t> splits(const BackboneTree& t,const std::vector<std::string>& names){
    std::vector<uint64_t> mask(t.nodes.size());
    for(size_t i=0;i<names.size();++i)mask[t.tips.at(names[i])]=uint64_t(1)<<i;
    std::set<uint64_t> result;uint64_t all=(uint64_t(1)<<names.size())-1;
    for(size_t i=t.nodes.size();i-->0;){for(int c:t.nodes[i].children)mask[i]|=mask[c];
        int count=__builtin_popcountll(mask[i]);
        if(t.nodes[i].parent>=0&&count>1&&count<int(names.size())-1)result.insert(mask[i]&1?all^mask[i]:mask[i]);
    }return result;
}
std::vector<double> metric(const BackboneTree& t,const std::vector<std::string>& names){
    std::vector<std::vector<std::pair<int,double>>> adj(t.nodes.size());
    for(size_t i=0;i<t.nodes.size();++i)if(t.nodes[i].parent>=0){int p=t.nodes[i].parent;double l=t.nodes[i].length;adj[i].emplace_back(p,l);adj[p].emplace_back(int(i),l);}
    std::vector<double> out(names.size()*names.size());
    for(size_t i=0;i<names.size();++i){std::vector<double>d(t.nodes.size(),-1);std::vector<int>q{t.tips.at(names[i])};d[q[0]]=0;
        for(size_t k=0;k<q.size();++k)for(auto [v,l]:adj[q[k]])if(d[v]<0){d[v]=d[q[k]]+l;q.push_back(v);}
        for(size_t j=0;j<names.size();++j)out[i*names.size()+j]=d[t.tips.at(names[j])];
    }return out;
}
int main(int argc,char**argv)try{
    require(argc==2,"Temporary test directory required");fs::path tmp=argv[1];
    const std::vector<std::string> labels={"a","b","c","d","e","f","g","h"};
    auto truth=read_text(tmp/"truth.nwk","(((a:1,b:1):2,(c:1,d:1):3):1,((e:1,f:1):2,(g:1,h:1):3):1);\n");
    auto d=metric(truth,labels);auto distance=[&](size_t a,size_t b){return d[a*labels.size()+b];};
    auto star=read_text(tmp/"star.nwk","(a:1,b:1,c:1,d:1,e:1,f:1,g:1,h:1);\n");
    ResolutionStats stats;auto resolved=resolve_dna_polytomies(star,labels,distance,stats);
    require(splits(resolved,labels)==splits(truth,labels),"Additive matrix failed to recover true resolution");
    auto recovered=metric(resolved,labels);for(size_t i=0;i<d.size();++i)require(std::abs(d[i]-recovered[i])<1e-12,"Additive resolution changed metric");
    require(stats.polytomies==1&&stats.added_internal_nodes==5,"Star resolution counts");
    auto partial=read_text(tmp/"partial.nwk","((a:1,b:1):2,c:4,d:4,(e:1,f:1):4,(g:1,h:1):5);\n");
    ResolutionStats ps;auto out=resolve_dna_polytomies(partial,labels,distance,ps);
    const auto before=splits(partial,labels),after=splits(out,labels);
    require(std::includes(after.begin(),after.end(),before.begin(),before.end()),"Changed an old split");
    require(after==splits(truth,labels),"Incident multi-leaf clade means failed on additive tree");
    ResolutionStats bs;auto binary=resolve_dna_polytomies(truth,labels,distance,bs);
    require(bs.polytomies==0&&splits(binary,labels)==splits(truth,labels),"Resolved tree is not a no-op");
    recovered=metric(binary,labels);for(size_t i=0;i<d.size();++i)require(std::abs(d[i]-recovered[i])<1e-12,"Binary root suppression changed metric");
    ResolutionStats zs;auto zero=resolve_dna_polytomies(star,labels,[](size_t a,size_t b){return a==b?0.:2.;},zs);
    require(zs.added_zero_length_edges==5,"Exact star ties not recorded as zero-length resolutions");
    bool failed=false;try{ResolutionStats x;resolve_dna_polytomies(star,labels,[](size_t,size_t){return -1.;},x);}catch(const std::invalid_argument&){failed=true;}
    require(failed,"Invalid evidence accepted");
    resolved.write((tmp/"out.nwk").string());auto reread=BackboneTree::read((tmp/"out.nwk").string());
    require(splits(reread,labels)==splits(resolved,labels),"Serialization changed topology");
    std::cout<<"DNA resolution: additive topology/metric, fixed splits, no-op, zero ties, validation, roundtrip passed\n";
    return 0;
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}
