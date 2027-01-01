#include "api.hpp"
#include <bits/stdc++.h>
#include <malloc.h>

namespace bench {
double *OShift,*M,*y,*z,*x_bound;
int ini_flag,n_flag,func_flag,*SS;
bool dense;
#include "cec.inc"
#undef PI
#undef E
#undef EPS
#undef INF
constexpr double optimum[] = {0,300,400,600,800,900,1800,2000,2200,2300,2400,2600,2700};
int d, f, fe, budget, firstBest, k;
int ticks[16];
double best=INFINITY, record[16], incumbent[20];
struct Finished {};

// Draw an independent Haar rotation for each component via Gaussian QR.
// Fix the determinant to +1. Do not reuse the solver's RNG stream.
double ortherr=0, minentry=1;
void rotation(std::mt19937_64& gen,double *a) {
    std::normal_distribution<double> normal;
    for(int i=0;i<d;i++){
        double *v=a+i*d;
        for(int j=0;j<d;j++) v[j]=normal(gen);
        for(int rep=0;rep<2;rep++) for(int l=0;l<i;l++){
            double *u=a+l*d, dot=std::inner_product(v,v+d,u,0.);
            for(int j=0;j<d;j++) v[j]-=u[j]*dot;
        }
        double r=std::sqrt(std::inner_product(v,v+d,v,0.));
        for(int j=0;j<d;j++) v[j]/=r;
    }
    double b[400], sign=1;
    std::copy_n(a,d*d,b);
    for(int i=0;i<d;i++){
        int pivot=i;
        for(int j=i+1;j<d;j++) if(std::abs(b[j*d+i])>std::abs(b[pivot*d+i])) pivot=j;
        if(pivot!=i){ std::swap_ranges(b+i*d,b+i*d+d,b+pivot*d);sign=-sign; }
        sign*=b[i*d+i];
        for(int j=i+1;j<d;j++){
            double w=b[j*d+i]/b[i*d+i];
            for(int l=i;l<d;l++) b[j*d+l]-=w*b[i*d+l];
        }
    }
    if(sign<0) for(int i=0;i<d;i++) a[i]=-a[i];
    for(int i=0;i<d;i++) for(int j=0;j<d;j++){
        double dot=std::inner_product(a+i*d,a+i*d+d,a+j*d,0.);
        ortherr=std::max(ortherr,std::abs(dot-(i==j)));
        minentry=std::min(minentry,std::abs(a[i*d+j]));
    }
    if(ortherr>1e-12 || minentry==0) throw std::runtime_error("invalid dense rotation");
}
void init(uint64_t instance) {
    dense=instance!=0;
    cec22_test_func(nullptr,nullptr,d,0,f); // load inputs, zero objective calls
    if(dense){
        std::mt19937_64 gen(instance);
        std::uniform_real_distribution<double> shift(-80.,80.);
        for(int j=0;j<(f<9?1:10);j++){
            for(int i=0;i<d;i++) OShift[j*d+i]=shift(gen);
            rotation(gen,M+j*d*d);
        }
        if(f>=6 && f<=8) std::shuffle(SS,SS+d,gen);
    }
    for(int i=0;i<16;i++){
        ticks[i]=(int)std::floor(std::pow((long double)d,i/5.L-3)*budget+1e-9L);
        record[i]=1e-8;
    }
}
double raw(const double* x) {
    double v, p[20];
    std::copy_n(x,d,p);
    cec22_test_func(p,&v,d,1,f);
    return v;
}
}
double evaluate(const double* x) {
    using namespace bench;
    for(int i=0;i<d;i++) if(!(std::abs(x[i])<=100)) throw std::runtime_error("infeasible query");
    if(fe>=budget) throw std::runtime_error("budget exceeded");
    double v=raw(x);
    ++fe;
    if(!std::isfinite(v)) throw std::runtime_error("invalid value");
    if(v<best) { best=v; firstBest=fe; std::copy_n(x,d,incumbent); }
    double err=best-optimum[f];
    if(k<16 && fe==ticks[k]) record[k++]=std::max(err,1e-8);
    if(err<1e-8 || fe==budget) throw Finished{};
    return v;
}
int main(int argc,char** argv) {
    using namespace bench;
    if(argc!=6) return 2;
    d=std::stoi(argv[1]); f=std::stoi(argv[2]);
    unsigned seed=std::stoul(argv[3]);
    uint64_t instance=std::stoull(argv[4]);
    budget=std::stoi(argv[5]);
    if((d!=10 && d!=20) || f<1 || f>12 || budget<10000) return 2;
    init(instance);
    std::cout<<std::setprecision(17);
    if(std::getenv("AUDIT_BENCH")){
        std::cout<<raw(OShift)-optimum[f]<<' '<<ortherr<<' '<<minentry;
        double x[20];
        while(std::cin>>x[0]){
            for(int j=1;j<d;j++) if(!(std::cin>>x[j])) return 3;
            std::cout<<' '<<raw(x);
        }
        std::cout<<'\n';return 0;
    }
    try { solve(d,budget,seed); }
    catch(const Finished&) {}
    if(fe!=budget && best-optimum[f]>=1e-8) throw std::runtime_error("premature exit");
    std::cout<<fe<<','<<best-optimum[f]<<','<<firstBest;
    for(double v:record) std::cout<<','<<v;
    std::cout<<'\n';
}
