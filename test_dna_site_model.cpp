#include "dna_site_model.h"
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>

using namespace rabbit_tree::site;

static void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

static Matrix generator(const Model& model) {
    Matrix q{};
    const size_t pairs[6][2]={{0,1},{0,2},{0,3},{1,2},{1,3},{2,3}};
    for (size_t k=0;k<6;++k) {
        const size_t i=pairs[k][0],j=pairs[k][1];
        q[4*i+j]=model.exchange[k]*model.pi[j];
        q[4*j+i]=model.exchange[k]*model.pi[i];
        q[4*i+i]-=q[4*i+j];q[4*j+j]-=q[4*j+i];
    }
    return q;
}

static void validate(const Model& model) {
    const auto q=generator(model);
    double mean=0;
    for(size_t i=0;i<4;++i)mean-=model.pi[i]*q[4*i+i];
    require(std::abs(mean-1)<2e-14,"GTR mean rate is not one");
    for(size_t k=0;k<4;++k)for(size_t m=0;m<4;++m) {
        double product=0;
        for(size_t i=0;i<4;++i)product+=model.eigenvectors[i][k]*model.eigenvectors[i][m];
        require(std::abs(product-(k==m?1:0))<2e-14,"Eigenvectors are not orthonormal");
    }
    for(size_t i=0;i<4;++i)for(size_t j=0;j<4;++j) {
        double reconstructed=0;
        for(size_t k=0;k<4;++k)
            reconstructed+=model.eigenvectors[i][k]*model.eigenvalues[k]*model.eigenvectors[j][k];
        const double expected=q[4*i+j]*std::sqrt(model.pi[i]/model.pi[j]);
        require(std::abs(reconstructed-expected)<1e-12*std::max(1.0,std::abs(expected)),"Eigenvalues/vectors do not reconstruct Q");
    }
    double gamma_sum=0;
    for(size_t k=0;k<4;++k) {
        require(model.gamma_rates[k]>0 && std::isfinite(model.gamma_rates[k]),"Invalid gamma conditional mean");
        if(k)require(model.gamma_rates[k]>model.gamma_rates[k-1],"Gamma means not ordered");
        gamma_sum+=model.gamma_rates[k];
    }
    require(std::abs(gamma_sum-4)<2e-14,"Gamma categories do not have mean one");
    for(double rate:{0.0,0.0001,0.1,1.0,4.0,25.0})for(double t:{0.0,1e-12,1e-7,0.001,0.1,1.0,10.0,100.0}) {
        const auto x=model.derivatives(t,rate);
        for(size_t i=0;i<4;++i) {
            double sum=0,first=0,second=0;
            for(size_t j=0;j<4;++j) {
                const double p=x.p[4*i+j];
                require(p>=0 && p<=1 && std::isfinite(p),"Invalid transition entry");
                sum+=p;first+=x.first[4*i+j];second+=x.second[4*i+j];
                require(std::abs(model.pi[i]*p-model.pi[j]*x.p[4*j+i])<2e-14,"Detailed balance violated");
                if(t==0 || rate==0)require(p==double(i==j),"P(0) is not exact identity");
            }
            require(std::abs(sum-1)<2e-14,"Transition rows do not sum to one");
            require(std::abs(first)<1e-11 && std::abs(second)<1e-8,"Derivative row sum is nonzero");
            double stationary=0;
            for(size_t j=0;j<4;++j)stationary+=model.pi[j]*x.p[4*j+i];
            require(std::abs(stationary-model.pi[i])<2e-14,"Stationarity violated");
        }
    }
    const auto a=model.transition(0.17),b=model.transition(0.41),combined=model.transition(0.58);
    for(size_t i=0;i<4;++i)for(size_t j=0;j<4;++j) {
        double product=0;
        for(size_t k=0;k<4;++k)product+=a[4*i+k]*b[4*k+j];
        require(std::abs(product-combined[4*i+j])<3e-14,"Transition semigroup failed");
    }
}

int main(int argc,char** argv) {
    try {
        const std::array<double,6> equal{{1,1,1,1,1,1}};
        for(const std::array<double,4> pi : {std::array<double,4>{{.25,.25,.25,.25}},{{.1,.2,.3,.4}}}) {
            const Model model(pi,equal,.7);
            const double beta=1/(1-(pi[0]*pi[0]+pi[1]*pi[1]+pi[2]*pi[2]+pi[3]*pi[3]));
            for(double t:{0.0,1e-12,.001,.2,1.0,10.0})for(double rate:{.1,1.0,4.0}) {
                const auto observed=model.derivatives(t,rate);
                const double attenuation=std::exp(-beta*t*rate);
                for(size_t i=0;i<4;++i)for(size_t j=0;j<4;++j) {
                    const double contrast=double(i==j)-pi[j],p=pi[j]+attenuation*contrast;
                    require(std::abs(observed.p[4*i+j]-p)<2e-14,"Analytic JC/F81 probability mismatch");
                    require(std::abs(observed.first[4*i+j]+beta*rate*attenuation*contrast)<2e-13,"Analytic JC/F81 first derivative mismatch");
                    require(std::abs(observed.second[4*i+j]-beta*beta*rate*rate*attenuation*contrast)<1e-12,"Analytic JC/F81 second derivative mismatch");
                }
            }
            validate(model);
        }
        const Model exponential({{.1,.2,.3,.4}},equal,1);
        double previous=1;
        for(size_t i=0;i<4;++i) {
            const double p=(i+1)/4.0;
            const double next=i==3 ? 0 : (1-p)*(1-std::log1p(-p));
            require(std::abs(exponential.gamma_rates[i]-4*(previous-next))<2e-14,"Gamma alpha=1 conditional mean mismatch");
            previous=next;
        }
        for(double bad:{0.0,-1.0,std::numeric_limits<double>::infinity(),std::numeric_limits<double>::quiet_NaN()}) {
            bool threw=false;try{Model m({{.25,.25,.25,.25}},equal,bad);}catch(const std::invalid_argument&){threw=true;}
            require(threw,"Invalid alpha accepted");
            auto pi=std::array<double,4>{{.1,.2,.3,.4}};pi[1]=bad;
            threw=false;try{Model m(pi,equal,1);}catch(const std::invalid_argument&){threw=true;}
            require(threw,"Invalid frequency accepted");
            auto rates=equal;rates[3]=bad;
            threw=false;try{Model m({{.25,.25,.25,.25}},rates,1);}catch(const std::invalid_argument&){threw=true;}
            require(threw,"Invalid exchangeability accepted");
        }
        for(double bad:{-1.0,std::numeric_limits<double>::infinity(),std::numeric_limits<double>::quiet_NaN()}) {
            bool threw=false;try{exponential.transition(bad);}catch(const std::invalid_argument&){threw=true;}
            require(threw,"Invalid branch length accepted");
            threw=false;try{exponential.transition(.1,bad);}catch(const std::invalid_argument&){threw=true;}
            require(threw,"Invalid site rate accepted");
        }
        bool unrepresentable=false;
        try {Model m({{1e-300,1e300,1e300,1e300}},equal,1);}
        catch(const std::invalid_argument&){unrepresentable=true;}
        require(unrepresentable,"Unrepresentable normalized frequency accepted");
        const auto stationary=exponential.derivatives(1e308,1e308);
        for(size_t i=0;i<4;++i)for(size_t j=0;j<4;++j) {
            require(std::abs(stationary.p[4*i+j]-exponential.pi[j])<2e-14,"Huge finite branch/rate failed stationary limit");
            require(stationary.first[4*i+j]==0 && stationary.second[4*i+j]==0,"Stationary derivative is nonzero/nonfinite");
        }
        std::ofstream transitions,gamma;
        if(argc==2) {
            transitions.open(std::string(argv[1])+".transitions.tsv");
            gamma.open(std::string(argv[1])+".gamma.tsv");
            transitions<<std::setprecision(17)<<"model\tt\trate";
            for(size_t i=0;i<4;++i)transitions<<"\tpi"<<i;
            for(size_t i=0;i<6;++i)transitions<<"\tr"<<i;
            for(const auto name:{"p","d","dd"})for(size_t i=0;i<16;++i)transitions<<'\t'<<name<<i;
            transitions<<'\n';
            gamma<<std::setprecision(17)<<"alpha\tr0\tr1\tr2\tr3\n";
        }
        std::mt19937_64 random(20261207);
        for(size_t model_id=0;model_id<24;++model_id) {
            std::array<double,4> pi;std::array<double,6> rates;
            for(auto& x:pi)x=.01+double(random()%10000)/10000;
            for(auto& x:rates)x=std::exp(-3+double(random()%10000)*6/10000);
            const Model model(pi,rates,.7);
            validate(model);
            if(argc==2)for(double t:{0.0,1e-12,1e-7,.001,.1,1.0,10.0,100.0})for(double rate:{0.0,.0001,.1,1.0,4.0,25.0}) {
                const auto value=model.derivatives(t,rate);
                transitions<<model_id<<'\t'<<t<<'\t'<<rate;
                for(auto p:model.pi)transitions<<'\t'<<p;
                for(auto r:model.exchange)transitions<<'\t'<<r;
                for(auto p:value.p)transitions<<'\t'<<p;
                for(auto d:value.first)transitions<<'\t'<<d;
                for(auto dd:value.second)transitions<<'\t'<<dd;
                transitions<<'\n';
            }
        }
        for(double alpha:{.05,.1,.3,.7,1.0,2.0,10.0}) {
            const Model model({{.1,.2,.3,.4}},equal,alpha);
            validate(model);
            if(argc==2) {gamma<<alpha;for(auto rate:model.gamma_rates)gamma<<'\t'<<rate;gamma<<'\n';}
        }
        if(argc==2 && (!transitions || !gamma))throw std::runtime_error("Cannot write independent-validation fixtures");
        std::cout<<"DNA model analytic JC/F81, gamma, reversible eigensystem, probability/derivative invariants, semigroup and invalid-input tests passed\n";
        return 0;
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
