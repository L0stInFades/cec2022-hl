// Compile the pristine upstream evaluator separately, with an empty WINDOWS.H.
#include <algorithm>
#include <iostream>
#include <iomanip>
double *OShift,*M,*y,*z,*x_bound;
int ini_flag,n_flag,func_flag,*SS;
void cec22_test_func(double*,double*,int,int,int);
int main(int argc,char** argv){
    if(argc!=3) return 1;
    int d=std::stoi(argv[1]),f=std::stoi(argv[2]);
    double x[20],v;
    cec22_test_func(x,&v,d,0,f);
    std::fill_n(y,d,0.);
    std::cout<<std::setprecision(17);
    while(std::cin>>x[0]){
        for(int j=1;j<d;j++) std::cin>>x[j];
        cec22_test_func(x,&v,d,1,f);
        std::cout<<v<<"\n";
    }
}
