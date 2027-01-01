// Post-run verification only. Link the same solver object to the original
// CEC source in the global namespace. bench:: supplies a shadow calculation
// and the pre-registered transforms. Only the pristine code supplies answers.
#define main unused_driver
#define evaluate unused_evaluation
#include "judge.cpp"
#undef evaluate
#undef main

double *OShift,*M,*y,*z,*x_bound;
int ini_flag,n_flag,func_flag,*SS;
void cec22_test_func(double*,double*,int,int,int);
namespace {
int used=0;
double record=INFINITY, solution[20];
struct Stop {};
}

double evaluate(const double* x){
    double v,copy[20];
    for(int i=0;i<bench::d;i++){
        if(!(std::abs(x[i])<=100))throw std::runtime_error("out of bounds");
        copy[i]=x[i];
    }
    cec22_test_func(copy,&v,bench::d,1,12);
    if(v!=bench::raw(x))throw std::runtime_error("upstream value differs");
    ++used;
    if(v<record){
        record=v;
        std::copy_n(x,bench::d,solution);
    }
    if(v-2700<1.e-8 || used==bench::budget)throw Stop{};
    return v;
}
int main(int argc,char** argv){
    if(argc!=4)return 2;
    const int d=std::stoi(argv[1]);
    const unsigned seed=std::stoul(argv[2]);
    const std::uint64_t inst=std::stoull(argv[3]);
    if(d!=10 && d!=20)return 2;
    bench::d=d;
    bench::f=12;
    bench::budget=(d==10?200000:1000000);
    bench::init(inst);
    cec22_test_func(nullptr,nullptr,d,0,12);
    if(inst){
        std::copy_n(bench::OShift,6*d,OShift);
        std::copy_n(bench::M,6*d*d,M);
    }
    // Fixed runs leave all upstream input files and loaded data untouched.
    if(!std::equal(OShift,OShift+6*d,bench::OShift) ||
       !std::equal(M,M+6*d*d,bench::M))return 3;
    try {solve(d,bench::budget,seed);}catch(const Stop&){}
    // Only after termination, measure position error against the first shift.
    double linf=0,l2=0;
    for(int i=0;i<d;i++){
        double gap=std::abs(solution[i]-OShift[i]);
        linf=std::max(linf,gap);
        l2=std::hypot(l2,gap);
    }
    std::cout<<std::setprecision(17)<<used<<' '<<record-2700<<' '<<linf<<' '<<l2<<'\n';
}
