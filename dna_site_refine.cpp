#include "dna_site_tree.h"
#include <chrono>
#include <iostream>

using namespace rabbit_tree::site;
int main(int argc,char** argv) {
    try {
        std::map<std::string,std::string> options;
        for(int i=1;i<argc;++i) {
            std::string key=argv[i];
            if(key=="--help") {
                std::cout<<"rabbittree-site-refine --alignment DNA.fna --tree sketch.nwk --output refined.nwk --report report.json\n"
                         <<"  [--rounds 4 --candidates 64 --model-sites 2048 --model-passes 2 --branch-passes 2 --calibrate-branches 0 --threads 32]\n";
                return 0;
            }
            if(i+1==argc || key.rfind("--",0)!=0 || options.count(key))throw std::runtime_error("Invalid/duplicate option");
            options[key]=argv[++i];
        }
        const std::set<std::string> known{"--alignment","--tree","--output","--report","--rounds","--candidates","--model-sites","--model-passes","--branch-passes","--calibrate-branches","--threads"};
        for(auto& kv:options)if(!known.count(kv.first))throw std::runtime_error("Unknown option: "+kv.first);
        auto required=[&](const std::string& key){auto it=options.find(key);if(it==options.end())throw std::runtime_error("Missing "+key);return it->second;};
        auto integer=[&](const std::string& key,int fallback,int low,int high){
            if(!options.count(key))return fallback;
            size_t end=0;int value=std::stoi(options[key],&end);
            if(end!=options[key].size() || value<low || value>high)throw std::runtime_error("Invalid "+key);
            return value;
        };
        int rounds=integer("--rounds",4,0,100),budget=integer("--candidates",64,1,100000);
        int model_sites=integer("--model-sites",2048,1,10000000),model_passes=integer("--model-passes",2,0,20);
        int branch_passes=integer("--branch-passes",2,0,20),threads=integer("--threads",32,1,1024);
        int calibration_passes=integer("--calibrate-branches",0,0,20);
        auto start=std::chrono::steady_clock::now();
        auto elapsed=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};
        omp_set_num_threads(threads);
        auto alignment=Alignment::read(required("--alignment"));
        auto tree=Graph::read(required("--tree"),alignment);
        auto patterns=Patterns::make(alignment),subset=Patterns::make(alignment,model_sites);
        std::array<double,6> rates{{1,1,1,1,1,1}};double alpha=1;auto pi=alignment.frequencies();
        Model model(pi,rates,alpha);
        std::cerr<<"native_sites leaves="<<alignment.names.size()<<" columns="<<alignment.columns<<" patterns="<<patterns.size()<<"\n";
        double initial=messages(tree,patterns,model,false).likelihood;
        // Distance-tree lengths are not model-fitted branch lengths. This
        // optional calibration separates their initial mismatch from rates.
        std::vector<double> calibration_trace{initial};
        for(int pass=0;pass<calibration_passes;++pass) {
            double ll=branch_pass(tree,patterns,model);calibration_trace.push_back(ll);
            std::cerr<<"calibration_pass="<<pass+1<<" logL="<<std::setprecision(12)<<ll<<" seconds="<<elapsed()<<"\n";
        }
        double model_ll=messages(tree,subset,model,false).likelihood;
        std::vector<double> model_trace{model_ll};
        for(int pass=0;pass<model_passes;++pass) {
            const double step=pass==0?2.:1.5;
            for(int coordinate=0;coordinate<6;++coordinate) {
                auto chosen_rates=rates;double chosen_alpha=alpha,best=model_ll;
                for(double factor:{1/step,step}) {
                    auto trial_rates=rates;double trial_alpha=alpha;
                    if(coordinate<5)trial_rates[coordinate]=std::max(.05,std::min(20.,rates[coordinate]*factor));
                    else trial_alpha=std::max(.05,std::min(10.,alpha*factor));
                    Model trial(pi,trial_rates,trial_alpha);
                    double ll=messages(tree,subset,trial,false).likelihood;
                    if(ll>best){best=ll;chosen_rates=trial_rates;chosen_alpha=trial_alpha;}
                }
                rates=chosen_rates;alpha=chosen_alpha;model=Model(pi,rates,alpha);model_ll=best;model_trace.push_back(best);
            }
            std::cerr<<"model_pass="<<pass+1<<" alpha="<<alpha<<" subset_logL="<<std::setprecision(12)<<model_ll<<" seconds="<<elapsed()<<"\n";
        }
        double fitted_model_ll=messages(tree,patterns,model,false).likelihood;
        std::vector<double> branch_trace{fitted_model_ll};
        for(int pass=0;pass<branch_passes;++pass) {
            double ll=branch_pass(tree,patterns,model);branch_trace.push_back(ll);
            std::cerr<<"branch_pass="<<pass+1<<" logL="<<ll<<" seconds="<<elapsed()<<"\n";
        }
        std::vector<RoundResult> history;
        for(int round=0;round<rounds;++round) {
            auto result=nni_round(tree,patterns,subset,model,budget);history.push_back(result);
            std::cerr<<"nni_round="<<round+1<<" generated="<<result.alternatives<<" scored="<<result.shortlisted<<" accepted="<<result.accepted
                     <<" gain="<<result.after-result.before<<" seconds="<<elapsed()<<"\n";
            if(!result.accepted)break;
        }
        double final=messages(tree,patterns,model,false).likelihood;
        tree.write(required("--output"));
        std::ofstream report(required("--report"));if(!report)throw std::runtime_error("Cannot write report");
        auto numbers=[&](const auto& values){report<<'[';bool first=true;for(auto v:values){if(!first)report<<',';first=false;report<<v;}report<<']';};
        report<<std::setprecision(15)<<"{\n\"method\":\"native GTR+Gamma4 bounded NNI\",\n\"external_inference\":false,\n\"leaves\":"<<alignment.names.size()
              <<",\n\"columns\":"<<alignment.columns<<",\n\"patterns\":"<<patterns.size()<<",\n\"threads\":"<<threads
              <<",\n\"requested_rounds\":"<<rounds<<",\n\"candidate_budget\":"<<budget<<",\n\"model_sites\":"<<subset.columns
              <<",\n\"initial_log_likelihood_default_model\":"<<initial<<",\n\"initial_log_likelihood_fitted_model\":"<<fitted_model_ll
              <<",\n\"final_log_likelihood\":"<<final<<",\n\"alpha\":"<<alpha<<",\n\"frequencies\":";numbers(pi);
        report<<",\n\"relative_exchangeabilities_AC_AG_AT_CG_CT_GT\":";numbers(rates);
        report<<",\n\"gamma_rates\":";numbers(model.gamma_rates);report<<",\n\"model_subset_trace\":";numbers(model_trace);
        report<<",\n\"branch_calibration_trace\":";numbers(calibration_trace);
        report<<",\n\"initial_branch_trace\":";numbers(branch_trace);report<<",\n\"rounds\":[";
        for(size_t i=0;i<history.size();++i) {
            if(i)report<<',';
            auto& r=history[i];report<<"{\"before\":"<<r.before<<",\"after\":"<<r.after<<",\"generated\":"<<r.alternatives
                <<",\"shortlisted\":"<<r.shortlisted<<",\"accepted\":"<<r.accepted<<",\"candidates\":[";
            for(size_t j=0;j<r.tested.size();++j) {auto& c=r.tested[j];if(j)report<<',';report<<"{\"edge\":"<<c.edge<<",\"alternative\":"<<c.alternative<<",\"gain\":"<<c.gain<<"}";}
            report<<"],\"chosen\":[";for(size_t j=0;j<r.chosen.size();++j){if(j)report<<',';report<<"["<<r.chosen[j].edge<<","<<r.chosen[j].alternative<<"]";}
            report<<"]}";
        }
        report<<"],\n\"seconds_cached_alignment_to_tree\":"<<elapsed()<<"\n}\n";
        return 0;
    } catch(const std::exception& error) {std::cerr<<"native_sites: "<<error.what()<<'\n';return 1;}
}
