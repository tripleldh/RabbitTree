// Fixed candidate union, preserving the archived pooled rule: proposal-panel
// branch fits and ordering, combined-panel acceptance. Included inside Tree.
struct PooledMove {
    LocalMove local;
    int source_id=-1,kind=0;
    double propose_gain=0,check_gain=0;
    std::vector<double> marker_gains;
};

LocalMove pooled_nni(const Neighborhood& n,int alternative,
                    const std::array<double,5>& base,const std::array<double,5>& fitted) const {
    auto m=spr_local(n.side[1],{n.u,n.v},n.side[2],n.edge);
    auto index=[&](int global){auto p=std::find(m.nodes.begin(),m.nodes.end(),global);
        if(p==m.nodes.end())throw std::logic_error("NNI vertex missing");return int(p-m.nodes.begin());};
    for(size_t j=0;j<m.before.size();++j){auto& e=m.before[j];
        int k=4;for(int x=0;x<4;++x)if(e.id==n.side[x])k=x;
        e.e=base[k];m.after[j]=e;m.after[j].e=fitted[k];
        int from=-1,to=-1;
        if(e.id==n.side[1]){from=n.u;to=n.v;}
        if(e.id==n.side[alternative==1?2:3]){from=n.v;to=n.u;}
        if(from>=0){auto& a=m.after[j];int f=index(from),t=index(to);
            if(a.u==f)a.u=t;else if(a.v==f)a.v=t;else throw std::logic_error("NNI endpoint mismatch");}
    }
    return m;
}

LocalMove pooled_spr(int cut,int attachment,int target) const {
    if(cut<0||target<0||size_t(cut)>=edges.size()||size_t(target)>=edges.size()||cut==target||
       attachment<0||size_t(attachment)>=nodes_||leaf_[attachment]>=0||
       (edges[cut].u!=attachment&&edges[cut].v!=attachment))throw std::invalid_argument("Invalid SPR descriptor");
    std::vector<int> parent(nodes_,-1),queue={attachment};parent[attachment]=attachment;
    int end=-1;
    for(size_t j=0;j<queue.size()&&end<0;++j){int u=queue[j];
        for(int e:adj_[u])if(e!=cut){if(e==target){end=u;break;}
            int v=other(e,u);if(parent[v]>=0)continue;parent[v]=u;queue.push_back(v);}
    }
    if(end<0)throw std::invalid_argument("SPR target is inside pruned subtree");
    std::vector<int> path={end};while(path.back()!=attachment)path.push_back(parent[path.back()]);
    std::reverse(path.begin(),path.end());
    if(path.size()<3||path.size()>5)throw std::invalid_argument("Short SPR requires 2..4 internal steps");
    int seed=-1;for(int e:adj_[attachment])if(other(e,attachment)==path[1])seed=e;
    return spr_local(cut,path,target,seed);
}

std::vector<std::tuple<int,int,int,double>> pooled_patch(const LocalMove& m,const std::vector<LocalEdge>& es) const {
    std::vector<std::tuple<int,int,int,double>> result;
    for(const auto& e:es)result.emplace_back(e.id,m.nodes[e.u],m.nodes[e.v],-std::log(e.e)/beta_);
    return result;
}

py::dict pooled_fixed(Tree& check,const std::vector<std::array<int,4>>& specs,
                      const std::vector<int>& marker,int marker_count){
    if(specs.empty()||marker_count<2||marker.size()!=check.length_||leaf_!=check.leaf_||pi_!=check.pi_)
        throw std::invalid_argument("Fixed candidates, checking markers and compatible trees required");
    for(int m:marker)if(m<0||m>=marker_count)throw std::invalid_argument("Invalid marker id");
    using Clock=std::chrono::steady_clock;auto start=Clock::now();
    auto elapsed=[&](){return std::chrono::duration<double>(Clock::now()-start).count();};
    double initial,initial_check,final,final_check,fit_seconds,selection_seconds;
    std::vector<PooledMove> trials(specs.size());
    auto all=neighborhoods();std::vector<int> lookup(edges.size(),-1);
    for(size_t j=0;j<all.size();++j)lookup[all[j].edge]=j;
    // Validate and construct all descriptors before parallel numerical work.
    for(size_t i=0;i<specs.size();++i){auto s=specs[i];auto& t=trials[i];t.source_id=i;t.kind=s[0];
        if(s[0]==0){
            if(s[1]<0||size_t(s[1])>=lookup.size()||lookup[s[1]]<0||(s[2]!=1&&s[2]!=2))throw std::invalid_argument("Invalid NNI descriptor");
            const auto& n=all[lookup[s[1]]];t.local=pooled_nni(n,s[2],n.e,n.e);
        }else if(s[0]==1)t.local=pooled_spr(s[1],s[2],s[3]);
        else throw std::invalid_argument("Unknown candidate type");
    }
    auto bits=spr_boundary_bits();std::set<std::vector<Split>> seen;
    // Preserve the FIRST occurrence: old NNIs precede additions. Never evict an
    // old candidate because a new proposal has a higher prescreen score.
    std::vector<PooledMove> unique;
    for(auto& t:trials){spr_key(t.local,bits);if(seen.insert(t.local.key).second)unique.push_back(std::move(t));}
    trials=std::move(unique);
    std::vector<size_t> order,accepted,compatible;
    std::vector<std::vector<size_t>> conflicts(trials.size());
    auto original=edges;
    {
        py::gil_scoped_release release;initial=messages();initial_check=check.messages();
        #pragma omp parallel for schedule(dynamic,1) num_threads(threads_)
        for(size_t i=0;i<trials.size();++i){auto& t=trials[i];auto s=specs[t.source_id];
            std::vector<double> a0,b0,a1,b1;
            double e0,e1;
            if(t.kind==0){const auto& n=all[lookup[s[1]]];auto base=n.e,fitted=n.e;
                double x=fit(n,0,base,true),y=fit(n,s[2],fitted,true);t.propose_gain=y-x;
                auto key=t.local.key;t.local=pooled_nni(n,s[2],base,fitted);t.local.key=key;
                check.coefficients(n,0,base,4,a0,b0);check.coefficients(n,s[2],fitted,4,a1,b1);e0=base[4];e1=fitted[4];
            }else{auto& m=t.local;
                double x=spr_fit(m,m.before,true),y=spr_fit(m,m.after,true);t.propose_gain=y-x;
                check.spr_coefficients(m,m.before,0,a0,b0);check.spr_coefficients(m,m.after,0,a1,b1);e0=m.before[0].e;e1=m.after[0].e;
            }
            t.marker_gains.assign(marker_count,0);
            for(size_t site=0;site<marker.size();++site)t.marker_gains[marker[site]]+=
                std::log(std::max(1e-300,a1[site]+e1*b1[site]))-std::log(std::max(1e-300,a0[site]+e0*b0[site]));
            for(double g:t.marker_gains)t.check_gain+=g;
        }
        fit_seconds=elapsed();auto select_start=elapsed();
        for(size_t i=0;i<trials.size();++i)for(size_t j=0;j<i;++j){bool conflict=false;
            for(int u:trials[i].local.nodes)if(std::find(trials[j].local.nodes.begin(),trials[j].local.nodes.end(),u)!=trials[j].local.nodes.end()){conflict=true;break;}
            if(conflict){conflicts[i].push_back(j);conflicts[j].push_back(i);}
        }
        order.resize(trials.size());std::iota(order.begin(),order.end(),0);
        std::stable_sort(order.begin(),order.end(),[&](size_t a,size_t b){return trials[a].propose_gain>trials[b].propose_gain;});
        std::vector<bool> used(nodes_,false);
        for(size_t i:order){const auto& t=trials[i];if(!(t.propose_gain>1&&t.propose_gain+t.check_gain>1))continue;
            bool conflict=false;for(int u:t.local.nodes)conflict=conflict||used[u];if(conflict)continue;
            for(int u:t.local.nodes)used[u]=true;compatible.push_back(i);
        }
        final=initial;final_check=initial_check;size_t count=compatible.size();
        while(count){edges=original;check.edges=original;
            for(size_t j=0;j<count;++j){const auto& m=trials[compatible[j]].local;spr_apply(m,m.after);check.spr_apply(m,m.after);}
            rebuild();check.rebuild();final=messages();final_check=check.messages();
            if(final+final_check>initial+initial_check+1e-4){accepted.assign(compatible.begin(),compatible.begin()+count);break;}count/=2;
        }
        if(!count){edges=original;check.edges=original;rebuild();check.rebuild();final=initial;final_check=initial_check;}
        selection_seconds=elapsed()-select_start;
    }
    py::list evidence;
    for(size_t i=0;i<trials.size();++i){const auto& t=trials[i];py::dict r;
        r["candidate_id"]=i;r["source_id"]=t.source_id;r["type"]=t.kind?"SPR":"NNI";r["descriptor"]=specs[t.source_id];
        r["propose_gain"]=t.propose_gain;r["check_gain"]=t.check_gain;r["check_marker_gains"]=t.marker_gains;
        r["pooled_gain"]=t.propose_gain+t.check_gain;r["touched_nodes"]=t.local.nodes;r["conflicts"]=conflicts[i];
        r["before_patch"]=pooled_patch(t.local,t.local.before);r["after_patch"]=pooled_patch(t.local,t.local.after);
        evidence.append(r);
    }
    std::vector<std::tuple<int,int,double>> output;for(const auto& e:edges)output.emplace_back(e.u,e.v,-std::log(e.e)/beta_);
    py::dict result;result["edges"]=output;result["candidates"]=evidence;result["accepted_candidate_ids"]=accepted;
    result["ranked_candidate_ids"]=order;result["initial_propose_ll"]=initial;result["initial_check_ll"]=initial_check;
    result["final_propose_ll"]=final;result["final_check_ll"]=final_check;result["fit_seconds"]=fit_seconds;
    result["selection_seconds"]=selection_seconds;result["native_seconds"]=elapsed();
    result["input_candidates"]=specs.size();result["unique_candidates"]=trials.size();return result;
}
