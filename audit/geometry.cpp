// Independent post-run geometry checks, never linked to a solver.
#define main frozen_entrypoint
#include "judge.cpp"
#undef main
void solve(int,int,unsigned){ throw std::runtime_error("no solver allowed"); }
void check(bool condition){ if(!condition) throw std::runtime_error("geometry mismatch"); }
int main(){
    using namespace bench;
    std::uint64_t instance;
    double worst=0,smallest=1,largest=0,anchor=0,discrepancy=0;
    int instances=0,rotations=0,axes=0;
    while(std::cin>>d>>f>>instance){
        check(instance!=0);
        budget=(d==10?200000:1000000);
        init(instance);
        instances++;
        for(int k=0;k<(f<9?1:10);k++){
            rotations++;
            double a[20][20]={};
            for(int i=0;i<d;i++){
                largest=std::max(largest,std::abs(OShift[d*k+i]));
                for(int j=0;j<d;j++){
                    a[i][j]=M[d*d*k+d*i+j];
                    smallest=std::min(smallest,std::abs(a[i][j]));
                    long double dot=0;
                    for(int h=0;h<d;h++)
                        dot+=(long double)M[d*d*k+d*h+i]*M[d*d*k+d*h+j];
                    worst=std::max(worst,double(std::abs(dot-(i==j))));
                }
            }
            // Row elimination without the generator's determinant routine.
            long double det=1;
            for(int i=0;i<d;i++){
                for(int j=i+1;j<d;j++) if(std::abs(a[i][i])<std::abs(a[j][i])){
                    std::swap(a[i],a[j]);det*=-1;
                }
                det*=a[i][i];
                for(int j=i+1;j<d;j++){
                    double c=a[j][i]/a[i][i];
                    for(int h=i;h<d;h++) a[j][h]-=c*a[i][h];
                }
            }
            check(std::abs(det-1)<1e-12);
        }
        anchor=std::max(anchor,std::abs(raw(OShift)-optimum[f]));
        if(f>=6 && f<=8){
            std::set<int> perm(SS,SS+d);
            check(int(perm.size())==d && *perm.begin()==1 && *perm.rbegin()==d);
        }
        if(f<=8){
            // Move by M^T times each latent basis vector. All axes must
            // influence the output. Also recompute F3 directly from z.
            for(int i=0;i<d;i++){
                double x[20],v[20]={};
                for(int j=0;j<d;j++) x[j]=OShift[j]+3.7*M[i*d+j];
                double value=raw(x)-optimum[f];
                check(value>1e-7);
                axes++;
                if(f==3){
                    for(int j=0;j<d;j++) for(int h=0;h<d;h++) v[j]+=M[j*d+h]*(x[h]-OShift[h]);
                    double sum=0;
                    for(int j=1;j<d;j++){
                        double r=std::hypot(v[j-1],v[j]);
                        double wave=std::sin(50*std::pow(r,.2));
                        sum+=std::sqrt(r)*(1+wave*wave);
                    }
                    discrepancy=std::max(discrepancy,std::abs(std::pow(sum/(d-1),2)-value));
                }
            }
        } else{
            // Each nontrivial composition should change if its first
            // component is deliberately evaluated with the identity rotation.
            double x[20],save[400];
            for(int j=0;j<d;j++) x[j]=OShift[j]+(j%3-1)*3.7;
            double orig=raw(x);
            std::copy_n(M,d*d,save);
            for(int j=0;j<d*d;j++) M[j]=j%(d+1)==0;
            check(std::abs(raw(x)-orig)>1e-12);
            std::copy_n(save,d*d,M);
        }
        free(SS);SS=nullptr;ini_flag=0;
    }
    check(instances==720 && worst<1e-12 && smallest>0 && largest<=80 && anchor<1e-8 && discrepancy<1e-10);
    std::cout<<std::setprecision(17)<<"dense_runs "<<instances<<"\nmatrices_including_unused "<<rotations
        <<"\nmax_abs_QtQ_error "<<worst<<"\nmin_abs_Q_entry "<<smallest
        <<"\nmax_abs_shift "<<largest<<"\nmax_anchor_error "<<anchor
        <<"\nactive_axes_F1_F8 "<<axes<<"\nmax_F3_reconstruction_error "<<discrepancy<<"\n";
}
