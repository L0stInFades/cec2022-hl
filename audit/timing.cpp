// Unscored timing harness, following TR section 2.2. No early success stop.
#define main unused_scoring_driver
#define evaluate unused_scoring_evaluator
#include "judge.cpp"
#undef evaluate
#undef main
double evaluate(const double* x){
    double y=bench::raw(x);
    if(++bench::fe==200000)throw bench::Finished{};
    return y;
}
int main(int argc,char** argv) {
    using namespace bench;
    if(argc!=4)return 1;
    d=std::stoi(argv[1]);
    f=1;
    int mode=std::stoi(argv[2]);
    unsigned seed=std::stoul(argv[3]);
    budget=200000;
    init(0);
    double x=.55,p[20]={};
    std::fill_n(p,d,.55);
    std::clock_t start=std::clock();
    if(mode==0){
        for(int i=0;i<200000;i++){
            x=x+x;
            x=x/2;
            x=x*x;
            x=std::sqrt(x);
            x=std::log(x);
            x=std::exp(x);
            x=x/(x+2);
        }
    }else if(mode==1){
        for(int i=0;i<200000;i++)x+=raw(p);
    }else{
        try {solve(d,200000,seed);}
        catch(const Finished&){}
        if(fe!=200000)return 2;
    }
    double elapsed=double(std::clock()-start)/CLOCKS_PER_SEC;
    std::cout<<std::setprecision(12)<<elapsed<<' '<<x<<'\n';
}
