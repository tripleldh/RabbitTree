// Common branch-optimization scope for each connected conflict component.
// Connected components are NOT cliques: selection retains the original
// pairwise conflict graph and can accept multiple compatible moves in one.

LocalMove scope_region(const std::vector<LocalMove>& moves,const std::vector<int>& group) const {
    std::set<int> core;
    for(int i:group)for(size_t j=0;j<moves[i].nodes.size();++j)if(moves[i].dirs[j]<0)core.insert(moves[i].nodes[j]);
    int anchor=*core.begin();std::vector<int> parent(nodes_,-1),queue={anchor};parent[anchor]=anchor;
    for(size_t j=0;j<queue.size();++j)for(int e:adj_[queue[j]]){int v=other(e,queue[j]);
        if(parent[v]>=0)continue;parent[v]=queue[j];queue.push_back(v);}
    auto endpoints=core;
    // Include connecting paths so every outside component attaches once.
    for(int u:endpoints)while(u!=anchor){core.insert(u);u=parent[u];}
    LocalMove m;m.nodes.assign(core.begin(),core.end());m.dirs.assign(core.size(),-1);
    std::vector<int> local_id(nodes_,-1);
    for(size_t j=0;j<m.nodes.size();++j)local_id[m.nodes[j]]=j;
    for(size_t eid=0;eid<edges.size();++eid){auto e=edges[eid];bool a=core.count(e.u),b=core.count(e.v);
        if(!a&&!b)continue;
        for(int u:{e.u,e.v})if(local_id[u]<0){
            local_id[u]=m.nodes.size();m.nodes.push_back(u);m.dirs.push_back(direction(eid,u));
        }
        m.before.push_back({int(eid),local_id[e.u],local_id[e.v],e.e});
    }
    m.after=m.before;return m;
}

std::vector<LocalEdge> scope_variant(const LocalMove& scope,const LocalMove& move) const {
    auto es=scope.before;
    auto index=[&](int u){auto it=std::find(scope.nodes.begin(),scope.nodes.end(),u);
        if(it==scope.nodes.end())throw std::logic_error("Candidate escaped common scope");return int(it-scope.nodes.begin());};
    for(const auto& change:move.after){auto it=std::find_if(es.begin(),es.end(),[&](const auto& e){return e.id==change.id;});
        if(it==es.end())throw std::logic_error("Candidate edge missing from common scope");
        *it={change.id,index(move.nodes[change.u]),index(move.nodes[change.v]),change.e};
    }
    return es;
}

// Dynamic, scaled variant of the existing F81 local coefficient kernel. Unlike
// the short-path kernel it also handles larger connected conflict regions.
void scope_coefficients(const LocalMove& m,const std::vector<LocalEdge>& es,int variable,
                        std::vector<double>& a,std::vector<double>& b,std::vector<double>& scales) const {
    size_t n=m.nodes.size();std::vector<std::vector<int>> adj(n),children(n);
    for(size_t e=0;e<es.size();++e){adj[es[e].u].push_back(e);adj[es[e].v].push_back(e);}
    std::vector<int> parent(n,-1),order={es[variable].u,es[variable].v};
    for(int u:order)parent[u]=u;
    for(size_t j=0;j<order.size();++j){int u=order[j];
        for(int e:adj[u])if(e!=variable){int v=es[e].u==u?es[e].v:es[e].u;
            if(v==parent[u])continue;
            if(parent[v]>=0)throw std::logic_error("Cycle in common scope");
            parent[v]=u;children[u].push_back(e);order.push_back(v);}
    }
    if(order.size()!=n)throw std::logic_error("Disconnected common scope");
    a.resize(length_);b.resize(length_);scales.resize(length_);
    std::vector<std::array<double,4>> z(n);std::vector<double> logscale(n);
    for(size_t s=0;s<length_;++s){
        for(auto it=order.rbegin();it!=order.rend();++it){int u=*it;logscale[u]=0;
            if(m.dirs[u]>=0){const float* q=msg(m.dirs[u],s);for(int k=0;k<4;++k)z[u][k]=q[k];continue;}
            z[u].fill(1.);
            for(int e:children[u]){int v=es[e].u==u?es[e].v:es[e].u;double avg=0;
                for(int k=0;k<4;++k)avg+=pi_[k]*z[v][k];double common=(1-es[e].e)*avg;
                for(int k=0;k<4;++k)z[u][k]*=es[e].e*z[v][k]+common;logscale[u]+=logscale[v];
                if(adj[u].size()>3){
                    double maximum=*std::max_element(z[u].begin(),z[u].end());
                    for(double& v:z[u])v/=maximum;logscale[u]+=std::log(maximum);
                }
            }
            double maximum=*std::max_element(z[u].begin(),z[u].end());
            for(double& v:z[u])v/=maximum;logscale[u]+=std::log(maximum);
        }
        int x=es[variable].u,y=es[variable].v;double mx=0,my=0,joint=0;
        for(int k=0;k<4;++k){mx+=pi_[k]*z[x][k];my+=pi_[k]*z[y][k];joint+=pi_[k]*z[x][k]*z[y][k];}
        a[s]=mx*my;b[s]=joint-a[s];scales[s]=logscale[x]+logscale[y];
    }
}

double scope_score(const LocalMove& m,const std::vector<LocalEdge>& es) const {
    std::vector<double> a,b,scale;scope_coefficients(m,es,0,a,b,scale);
    double score=0;for(size_t s=0;s<length_;++s)score+=scale[s]+std::log(std::max(1e-300,a[s]+es[0].e*b[s]));
    return score;
}

double scope_fit(const LocalMove& m,std::vector<LocalEdge>& es,int sweeps) const {
    std::vector<double> a,b,scale;
    // Original global edge-ID order is identical for baseline and alternatives.
    // Same fixed sweeps for every tree; no reference- or score-driven tuning.
    for(int pass=0;pass<sweeps;++pass)for(size_t e=0;e<es.size();++e){
        scope_coefficients(m,es,e,a,b,scale);es[e].e=optimize(a,b,es[e].e);
    }
    return scope_score(m,es);
}

py::dict scope_fixed(Tree& check,const std::vector<std::array<int,4>>& specs,
                     const std::vector<std::vector<int>>& components,int sweeps){
    if(specs.empty()||components.empty()||sweeps<0||sweeps>20||leaf_!=check.leaf_||pi_!=check.pi_)
        throw std::invalid_argument("Compatible trees, fixed candidates and bounded sweeps required");
    using Clock=std::chrono::steady_clock;auto start=Clock::now();
    auto elapsed=[&](){return std::chrono::duration<double>(Clock::now()-start).count();};
    auto all=neighborhoods();std::vector<int> lookup(edges.size(),-1);
    for(size_t j=0;j<all.size();++j)lookup[all[j].edge]=j;
    std::vector<LocalMove> moves;std::vector<int> group_of(specs.size(),-1);
    for(auto s:specs){
        if(s[0]==0){if(s[1]<0||size_t(s[1])>=lookup.size()||lookup[s[1]]<0||(s[2]!=1&&s[2]!=2))throw std::invalid_argument("Invalid NNI");
            auto n=all[lookup[s[1]]];moves.push_back(pooled_nni(n,s[2],n.e,n.e));
        }else if(s[0]==1)moves.push_back(pooled_spr(s[1],s[2],s[3]));
        else throw std::invalid_argument("Unknown candidate type");
    }
    std::vector<LocalMove> scopes;
    for(size_t g=0;g<components.size();++g){if(components[g].empty())throw std::invalid_argument("Empty scope group");
        for(int i:components[g]){if(i<0||size_t(i)>=specs.size()||group_of[i]>=0)throw std::invalid_argument("Invalid scope partition");group_of[i]=g;}
        scopes.push_back(scope_region(moves,components[g]));
    }
    if(std::find(group_of.begin(),group_of.end(),-1)!=group_of.end())throw std::invalid_argument("Scope partition incomplete");
    std::vector<double> base(scopes.size()),base_check(scopes.size()),score(specs.size()),score_check(specs.size());
    std::vector<std::vector<LocalEdge>> fitted_base(scopes.size()),fitted_after(specs.size());
    double message_seconds,fit_seconds;
    {
        py::gil_scoped_release release;messages();check.messages();message_seconds=elapsed();
        #pragma omp parallel for schedule(dynamic,1) num_threads(threads_)
        for(size_t g=0;g<scopes.size();++g){fitted_base[g]=scopes[g].before;
            base[g]=scope_fit(scopes[g],fitted_base[g],sweeps);base_check[g]=check.scope_score(scopes[g],fitted_base[g]);}
        #pragma omp parallel for schedule(dynamic,1) num_threads(threads_)
        for(size_t i=0;i<specs.size();++i){int g=group_of[i];fitted_after[i]=scope_variant(scopes[g],moves[i]);
            score[i]=scope_fit(scopes[g],fitted_after[i],sweeps);score_check[i]=check.scope_score(scopes[g],fitted_after[i]);}
        fit_seconds=elapsed()-message_seconds;
    }
    py::list groups,rows;
    for(size_t g=0;g<scopes.size();++g){py::dict r;r["scope_id"]=g;r["candidate_ids"]=components[g];
        r["optimized_edges"]=scopes[g].before.size();r["local_vertices"]=scopes[g].nodes.size();
        r["before_propose_ll"]=base[g];r["before_check_ll"]=base_check[g];r["before_patch"]=pooled_patch(scopes[g],fitted_base[g]);groups.append(r);}
    for(size_t i=0;i<specs.size();++i){int g=group_of[i];py::dict r;r["candidate_id"]=i;r["scope_id"]=g;
        r["propose_gain"]=score[i]-base[g];r["check_gain"]=score_check[i]-base_check[g];
        r["pooled_gain"]=score[i]+score_check[i]-base[g]-base_check[g];
        r["after_patch"]=pooled_patch(scopes[g],fitted_after[i]);rows.append(r);}
    py::dict out;out["groups"]=groups;out["candidates"]=rows;out["message_seconds"]=message_seconds;
    out["fit_seconds"]=fit_seconds;out["native_seconds"]=elapsed();out["sweeps"]=sweeps;
    out["model"]="Same F81 and proposal-panel frequencies; fit proposal markers, score checking markers at fixed parameters";
    return out;
}
