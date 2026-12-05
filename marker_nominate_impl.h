// Included in Tree. Both NNI alternatives survive the cheap prescreen. The
// optional legacy arm reproduces the old winner-per-edge for the wide B
// end-to-end control only; it is NOT used in the 64-slot comparison.
py::dict nominate_nni(int legacy_budget){
    if(legacy_budget<0||categorical_)throw std::invalid_argument("Nonnegative legacy budget and single-rate model required");
    using Clock=std::chrono::steady_clock;auto started=Clock::now();
    auto elapsed=[&](){return std::chrono::duration<double>(Clock::now()-started).count();};
    auto all=neighborhoods();
    struct Row { Neighborhood n;std::array<double,3> scores;int best;double gain; };
    std::vector<Row> rows(all.size());
    struct Legacy {int edge,alternative;double gain;};std::vector<Legacy> legacy;
    double quick_seconds=0;
    {
        py::gil_scoped_release release;messages();
        #pragma omp parallel for schedule(dynamic,1) num_threads(threads_)
        for(size_t i=0;i<all.size();++i){auto& row=rows[i];row.n=all[i];
            for(int t=0;t<3;++t){auto e=row.n.e;row.scores[t]=fit(row.n,t,e,false);}
            row.best=row.scores[1]>row.scores[2]?1:2;
            row.gain=row.scores[row.best]-row.scores[0];
        }
        std::stable_sort(rows.begin(),rows.end(),[](const auto& a,const auto& b){return a.gain>b.gain;});
        quick_seconds=elapsed();
        legacy.resize(std::min(rows.size(),size_t(legacy_budget)));
        #pragma omp parallel for schedule(dynamic,1) num_threads(threads_)
        for(size_t i=0;i<legacy.size();++i){std::array<double,3> score;
            for(int t=0;t<3;++t){auto e=rows[i].n.e;score[t]=fit(rows[i].n,t,e,true);}
            int best=score[1]>score[2]?1:2;legacy[i]={rows[i].n.edge,best,score[best]-score[0]};
        }
        std::stable_sort(legacy.begin(),legacy.end(),[](const auto& a,const auto& b){return a.gain>b.gain;});
    }
    py::list records,old;
    for(size_t i=0;i<rows.size();++i){const auto& x=rows[i];py::dict r;
        r["edge_id"]=x.n.edge;r["edge_rank"]=i;r["edge_score"]=x.gain;
        r["prescreen_gains"]=std::array<double,2>{x.scores[1]-x.scores[0],x.scores[2]-x.scores[0]};
        r["preferred_alternative"]=x.best;records.append(r);
    }
    for(auto x:legacy){py::dict r;r["edge_id"]=x.edge;r["alternative"]=x.alternative;r["propose_gain"]=x.gain;old.append(r);}
    py::dict result;result["edges"]=records;result["legacy_winners"]=old;
    result["nni_alternatives_generated"]=2*all.size();result["central_only_prescreen_seconds"]=quick_seconds;
    result["legacy_extra_full_fit_seconds"]=elapsed()-quick_seconds;result["native_seconds"]=elapsed();
    result["legacy_alternative_full_fits"]=2*legacy.size();result["legacy_baseline_full_fits"]=legacy.size();
    result["reference_used"]=false;return result;
}
