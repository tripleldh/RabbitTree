// Included inside Tree: reuse normalized directional F81 pruning messages and
// the existing bounded one-dimensional branch optimizer. No reference labels,
// ML control tree, or marker cross-validation enters this experiment.
struct LocalEdge { int id,u,v; double e; };
struct LocalMove {
    int cut,attachment,target,hops,seed_edge;
    std::vector<int> nodes,dirs;
    std::vector<LocalEdge> before,after;
    std::vector<std::vector<uint64_t>> key;
    double quick=0,gain=0,base_ll=0,trial_ll=0;
};
using Split=std::vector<uint64_t>;

std::vector<Split> spr_boundary_bits() const {
    size_t words=(states_.size()+63)/64;
    std::vector<Split> below(nodes_,Split(words));
    for(auto it=order_.rbegin();it!=order_.rend();++it){
        int u=*it;
        if(leaf_[u]>=0)below[u][leaf_[u]/64]|=uint64_t(1)<<(leaf_[u]%64);
        if(u!=root_)for(size_t k=0;k<words;++k)below[parent_[u]][k]|=below[u][k];
    }
    std::vector<Split> bits(2*edges.size(),Split(words));
    for(size_t e=0;e<edges.size();++e)for(int u:{edges[e].u,edges[e].v}){
        int v=other(e,u),d=direction(e,u);
        if(parent_[u]==v)bits[d]=below[u];
        else for(size_t k=0;k<words;++k)bits[d][k]=below[root_][k]^below[v][k];
    }
    return bits;
}

// Construct the affected path only. Boundary vertices stand for entire fixed
// subtrees, each represented by its ORIGINAL incoming likelihood message.
LocalMove spr_local(int cut,const std::vector<int>& path,int target,int seed) const {
    // The bounded local kernel has a binary path and arbitrary fixed boundary
    // subtrees. Do not traverse/resolve a placement polytomy implicitly.
    if(path.size()<2||path.size()>5)throw std::invalid_argument("SPR path requires 1..4 internal steps");
    for(int u:path)if(u<0||size_t(u)>=nodes_||leaf_[u]>=0||adj_[u].size()!=3)
        throw std::invalid_argument("SPR path must have binary internal vertices");
    LocalMove m;m.cut=cut;m.attachment=path.front();m.target=target;
    m.hops=int(path.size())-1;m.seed_edge=seed;m.nodes=path;
    m.dirs.assign(path.size(),-1);
    std::set<int> found;
    for(size_t i=0;i<path.size();++i)for(int e:adj_[path[i]]){
        if(!found.insert(e).second)continue;
        int v=other(e,path[i]);auto pos=std::find(path.begin(),path.end(),v);int j;
        if(pos==path.end()){
            j=m.nodes.size();m.nodes.push_back(v);m.dirs.push_back(direction(e,v));
        }else j=pos-path.begin();
        m.before.push_back({e,int(i),j,edges[e].e});
    }
    auto index=[&](int e){for(size_t j=0;j<m.before.size();++j)if(m.before[j].id==e)return int(j);throw std::logic_error("Missing local edge");};
    int first=-1,sibling=-1;
    for(int e:adj_[path.front()])if(e!=cut){if(other(e,path.front())==path[1])first=e;else sibling=e;}
    if(first<0||sibling<0||leaf_[path.front()]>=0)throw std::logic_error("Invalid SPR attachment");
    int fi=index(first),si=index(sibling),ti=index(target);
    auto opposite=[](const LocalEdge& e,int u){return e.u==u?e.v:e.u;};
    int x=opposite(m.before[si],0),b=opposite(m.before[ti],int(path.size())-1);
    m.after=m.before;
    // Suppress the old attachment, then reuse exactly that vertex to subdivide
    // the target. Fixed subtree identities and all leaf labels are preserved.
    m.after[fi]={first,x,1,std::clamp(m.before[fi].e*m.before[si].e,eps,1-eps)};
    double half=std::sqrt(m.before[ti].e);
    m.after[si]={sibling,int(path.size())-1,0,half};
    m.after[ti]={target,0,b,half};
    return m;
}

std::vector<Split> spr_splits(const LocalMove& m,const std::vector<LocalEdge>& es,
                             const std::vector<Split>& boundary) const {
    size_t n=m.nodes.size(),words=boundary[0].size();
    std::vector<std::vector<int>> adj(n);
    for(size_t e=0;e<es.size();++e){adj[es[e].u].push_back(e);adj[es[e].v].push_back(e);}
    std::vector<int> parent(n,-1),order={0};parent[0]=0;
    for(size_t j=0;j<order.size();++j)for(int e:adj[order[j]]){
        int u=order[j],v=es[e].u==u?es[e].v:es[e].u;
        if(v==parent[u])continue;
        if(parent[v]>=0)throw std::logic_error("Cycle in local SPR");
        parent[v]=u;order.push_back(v);
    }
    if(order.size()!=n)throw std::logic_error("Disconnected local SPR");
    std::vector<Split> below(n,Split(words));
    for(auto it=order.rbegin();it!=order.rend();++it){int u=*it;
        if(m.dirs[u]>=0)below[u]=boundary[m.dirs[u]];
        if(u)for(size_t k=0;k<words;++k)below[parent[u]][k]|=below[u][k];
    }
    std::vector<Split> splits;
    for(size_t u=1;u<n;++u)if(m.dirs[u]<0&&m.dirs[parent[u]]<0){
        Split s=below[u];if(s[0]&1)for(size_t k=0;k<words;++k)s[k]^=below[0][k];
        splits.push_back(std::move(s));
    }
    std::sort(splits.begin(),splits.end());return splits;
}

void spr_key(LocalMove& m,const std::vector<Split>& boundary) const {
    auto before=spr_splits(m,m.before,boundary),after=spr_splits(m,m.after,boundary);
    // Exact bitsets, not probabilistic hashes: different descriptions of the
    // same full-tree topology cannot consume multiple candidate slots.
    for(const auto& s:before)if(!std::binary_search(after.begin(),after.end(),s))m.key.push_back(s);
    m.key.push_back({});
    for(const auto& s:after)if(!std::binary_search(before.begin(),before.end(),s))m.key.push_back(s);
}

// For a fixed edge and all other lengths, F81 site likelihood is a+b*e.
// Root the two local components at that edge and reuse external messages.
void spr_coefficients(const LocalMove& m,const std::vector<LocalEdge>& es,int variable,
                      std::vector<double>& a,std::vector<double>& b) const {
    size_t n=m.nodes.size();if(n>16)throw std::logic_error("Local path capacity exceeded");
    std::array<std::vector<int>,16> children;
    std::array<int,16> parent;parent.fill(-1);
    int x=es[variable].u,y=es[variable].v;parent[x]=x;parent[y]=y;
    std::vector<int> order={x,y};
    for(size_t j=0;j<order.size();++j){int u=order[j];
        for(size_t k=0;k<es.size();++k)if(int(k)!=variable&&(es[k].u==u||es[k].v==u)){
            int v=es[k].u==u?es[k].v:es[k].u;
            if(v==parent[u])continue;
            if(parent[v]>=0)throw std::logic_error("Invalid local coefficient tree");
            parent[v]=u;children[u].push_back(k);order.push_back(v);
        }
    }
    if(order.size()!=n)throw std::logic_error("Incomplete local coefficient tree");
    a.resize(length_);b.resize(length_);
    for(size_t s=0;s<length_;++s){
        double z[16][4];
        for(auto it=order.rbegin();it!=order.rend();++it){int u=*it;
            if(m.dirs[u]>=0){const float* q=msg(m.dirs[u],s);for(int k=0;k<4;++k)z[u][k]=q[k];continue;}
            for(int k=0;k<4;++k)z[u][k]=1.;
            for(int e:children[u]){int v=es[e].u==u?es[e].v:es[e].u;
                double avg=0;for(int k=0;k<4;++k)avg+=pi_[k]*z[v][k];
                double c=(1-es[e].e)*avg;
                for(int k=0;k<4;++k)z[u][k]*=es[e].e*z[v][k]+c;
            }
        }
        double mx=0,my=0,joint=0;
        for(int k=0;k<4;++k){mx+=pi_[k]*z[x][k];my+=pi_[k]*z[y][k];joint+=pi_[k]*z[x][k]*z[y][k];}
        a[s]=mx*my;b[s]=joint-a[s];
    }
}

double spr_fit(const LocalMove& m,std::vector<LocalEdge>& es,bool full) const {
    std::vector<double> a,b;
    auto fit_edge=[&](int k){spr_coefficients(m,es,k,a,b);es[k].e=optimize(a,b,es[k].e);};
    std::vector<int> inner;
    for(size_t k=0;k<es.size();++k)if(m.dirs[es[k].u]<0&&m.dirs[es[k].v]<0)inner.push_back(k);
    for(int k:inner)fit_edge(k);
    if(full)for(int pass=0;pass<2;++pass)for(size_t k=0;k<es.size();++k)fit_edge(k);
    for(int k:inner)fit_edge(k);
    int last=inner.back();double score=0;
    for(size_t s=0;s<length_;++s)score+=std::log(std::max(1e-300,a[s]+es[last].e*b[s]));
    return score;
}

void spr_apply(const LocalMove& m,const std::vector<LocalEdge>& es){
    for(const auto& e:es)edges[e.id]={m.nodes[e.u],m.nodes[e.v],e.e};
}

py::dict short_spr(int budget,int radius,bool enable_spr,bool nominate_only=false){
    if(budget<1||radius<2||radius>4||categorical_)throw std::invalid_argument("Positive budget, radius 2..4 and single-rate F81 required");
    using Clock=std::chrono::steady_clock;auto start=Clock::now();
    auto elapsed=[&](){return std::chrono::duration<double>(Clock::now()-start).count();};
    double initial=0,final=0,message_seconds=0,nni_seconds=0,generate_seconds=0,spr_seconds=0,fit_seconds=0,select_seconds=0;
    size_t nni_count=0,spr_count=0,seed_count=0,passing=0,compatible_count=0;
    auto original=edges;
    std::vector<LocalMove> pool;
    std::vector<size_t> accepted;
    {
        py::gil_scoped_release release;initial=final=messages();message_seconds=elapsed();
        auto boundary=spr_boundary_bits();std::set<std::vector<Split>> seen;
        auto all=neighborhoods();
        for(const auto& n:all)for(int target:{n.side[2],n.side[3]}){
            auto m=spr_local(n.side[1],{n.u,n.v},target,n.edge);spr_key(m,boundary);
            if(seen.insert(m.key).second)pool.push_back(std::move(m));
        }
        nni_count=pool.size();
        #pragma omp parallel for schedule(dynamic,1) num_threads(threads_)
        for(size_t i=0;i<nni_count;++i){auto& m=pool[i];auto a=m.before,b=m.after;m.quick=spr_fit(m,b,false)-spr_fit(m,a,false);}
        std::stable_sort(pool.begin(),pool.end(),[](const auto& a,const auto& b){return a.quick>b.quick;});
        nni_seconds=elapsed()-message_seconds;auto generation_start=elapsed();
        if(enable_spr){
            std::set<int> seeds;
            for(size_t i=0;i<std::min(pool.size(),size_t(budget));++i)seeds.insert(pool[i].seed_edge);
            seed_count=seeds.size();
            for(int seed:seeds)for(int u:{edges[seed].u,edges[seed].v}){
                int v=other(seed,u);
                for(int cut:adj_[u])if(cut!=seed){
                    std::vector<std::vector<int>> paths={{u,v}};
                    for(size_t at=0;at<paths.size();++at){const auto path=paths[at];int end=path.back(),prev=path[path.size()-2];
                        for(int target:adj_[end]){int b=other(target,end);if(b==prev)continue;
                            if(path.size()>=3){auto m=spr_local(cut,path,target,seed);spr_key(m,boundary);
                                if(seen.insert(m.key).second)pool.push_back(std::move(m));}
                            if(int(path.size())<=radius&&leaf_[b]<0&&adj_[b].size()==3){auto next=path;next.push_back(b);paths.push_back(std::move(next));}
                        }
                    }
                }
            }
        }
        spr_count=pool.size()-nni_count;generate_seconds=elapsed()-generation_start;auto quick_start=elapsed();
        #pragma omp parallel for schedule(dynamic,1) num_threads(threads_)
        for(size_t i=nni_count;i<pool.size();++i){auto& m=pool[i];auto a=m.before,b=m.after;m.quick=spr_fit(m,b,false)-spr_fit(m,a,false);}
        spr_seconds=elapsed()-quick_start;
        std::stable_sort(pool.begin(),pool.end(),[](const auto& a,const auto& b){return a.quick>b.quick;});
        pool.resize(std::min(pool.size(),size_t(budget)));auto fit_start=elapsed();
        if(!nominate_only){
        #pragma omp parallel for schedule(dynamic,1) num_threads(threads_)
        for(size_t i=0;i<pool.size();++i){auto& m=pool[i];m.base_ll=spr_fit(m,m.before,true);m.trial_ll=spr_fit(m,m.after,true);m.gain=m.trial_ll-m.base_ll;}
        std::stable_sort(pool.begin(),pool.end(),[](const auto& a,const auto& b){return a.gain>b.gain;});
        fit_seconds=elapsed()-fit_start;auto select_start=elapsed();
        std::vector<bool> used(nodes_,false);std::vector<size_t> compatible;
        for(size_t i=0;i<pool.size();++i){const auto& m=pool[i];if(!(m.gain>1.))continue;++passing;
            bool conflict=false;for(int u:m.nodes)conflict=conflict||used[u];if(conflict)continue;
            for(int u:m.nodes)used[u]=true;compatible.push_back(i);
        }
        compatible_count=compatible.size();size_t count=compatible.size();
        while(count){edges=original;for(size_t j=0;j<count;++j)spr_apply(pool[compatible[j]],pool[compatible[j]].after);
            rebuild();double trial=messages();if(trial>initial+1e-4){final=trial;accepted.assign(compatible.begin(),compatible.begin()+count);break;}count/=2;
        }
        if(!count){edges=original;rebuild();final=initial;}
        select_seconds=elapsed()-select_start;
        }
    }
    auto patch=[&](const LocalMove& m,const std::vector<LocalEdge>& es){
        std::vector<std::tuple<int,int,int,double>> out;
        for(const auto& e:es)out.emplace_back(e.id,m.nodes[e.u],m.nodes[e.v],-std::log(e.e)/beta_);
        return out;
    };
    py::list evidence;
    for(size_t i=0;i<pool.size();++i){const auto& m=pool[i];py::dict row;
        row["candidate_id"]=i;row["type"]=m.hops==1?"NNI":"SPR";row["hops"]=m.hops;
        row["cut_edge"]=m.cut;row["attachment_node"]=m.attachment;row["target_edge"]=m.target;row["seed_edge"]=m.seed_edge;
        row["prescreen_gain"]=m.quick;row["local_gain"]=m.gain;row["local_before_ll"]=m.base_ll;row["local_after_ll"]=m.trial_ll;
        row["before_patch"]=patch(m,m.before);row["after_patch"]=patch(m,m.after);
        row["changed_splits"]=int((m.key.size()-1)/2);row["touched_nodes"]=m.nodes;evidence.append(row);
    }
    std::vector<std::tuple<int,int,double>> output;for(const auto& e:edges)output.emplace_back(e.u,e.v,-std::log(e.e)/beta_);
    py::dict result;result["edges"]=output;result["candidates"]=evidence;result["accepted_candidate_ids"]=accepted;
    result["initial_log_likelihood"]=initial;result["final_log_likelihood"]=final;
    result["nni_prescreened"]=nni_count;result["spr_prescreened"]=spr_count;result["extended_seed_edges"]=seed_count;
    result["fully_scored_candidates"]=nominate_only?size_t(0):pool.size();result["locally_passing_candidates"]=passing;result["compatible_candidates"]=compatible_count;
    result["message_seconds"]=message_seconds;result["nni_prescreen_seconds"]=nni_seconds;
    result["spr_generation_seconds"]=generate_seconds;result["spr_prescreen_seconds"]=spr_seconds;
    result["full_fit_seconds"]=fit_seconds;result["selection_full_check_seconds"]=select_seconds;result["native_seconds"]=elapsed();
    result["messages_bytes"]=messages_.size()*sizeof(float);result["model"]="F81 single rate; ALL frozen DNA columns, empirical frequencies";
    result["rounds"]=1;result["radius"]=radius;result["enable_spr"]=enable_spr;
    result["nomination_only"]=nominate_only;return result;
}
