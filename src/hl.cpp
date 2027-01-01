#include "api.hpp"
#include "math.hpp"

namespace hl {
int calls;
bool trace;
mt19937 rng;
normal_distribution<double> normal;
double unif(){return generate_canonical<double,53>(rng);}
V gauss(){V x;for(int j=0;j<n;j++) x[j]=normal(rng);return x;}
V uniform(){V x;for(int j=0;j<n;j++) x[j]=200*unif()-100;return x;}
struct Point {
    V x;
    double f=INFINITY;
    bool operator<(const Point& b) const {return f<b.f;}
};
Point best;
Point query(V x){
    x=box(x);
    ++calls;
    Point p{x,evaluate(x.a)};
    if(p<best) best=p;
    return p;
}
void logstage(const char* name){
    if(trace) fprintf(stderr,"%7d  %-14s %.15g\n",calls,name,best.f);
}

// One-dimensional local minimization on a feasible chord. Parabolic steps
// with a golden section fallback, also valid if the chord ends at the box.
Point brent(Point p,V u,double l,double r,double t=0,double eps=1e-7){
    if(r-l<eps) return p;
    V x=p.x-u*t;
    double w=t,v=t,fw=p.f,fv=p.f,e=0,h=0;
    for(int i=0;i<105;i++){
        double mid=(l+r)/2;
        if(abs(t-mid)<=2*eps-(r-l)/2) break;
        bool use=false;
        if(abs(e)>eps){
            double a=(t-w)*(p.f-fv),b=(t-v)*(p.f-fw);
            double num=(t-v)*b-(t-w)*a,den=2*(b-a);
            if(den>0) num=-num;
            den=abs(den);
            if(abs(num)<abs(.5*den*e) && num>den*(l-t) && num<den*(r-t)){
                e=h; h=num/den;use=true;
                if(min(t+h-l,r-t-h)<2*eps) h=copysign(eps,mid-t);
            }
        }
        if(!use){e=t<mid?r-t:l-t;h=.3819660112501051*e;}
        double s=t+copysign(max(abs(h),eps),h);
        Point q=query(x+u*s);
        if(q<p){
            (s<t?r:l)=t;
            v=w;fv=fw;w=t;fw=p.f;t=s;p=q;
        } else {
            (s<t?l:r)=s;
            if(q.f<=fw || w==t){v=w;fv=fw;w=s;fw=q.f;}
            else if(q.f<=fv || v==t || v==w){v=s;fv=q.f;}
        }
    }
    return p;
}
V gradient(Point p,double h=1e-5){
    V g;
    for(int j=0;j<n;j++){
        V v=h*axis(j);
        g[j]=(query(p.x+v).f-query(p.x-v).f)/(2*h);
    }
    return g;
}
Point polish(Point p,int iters=100,double h=1e-5){
    V g=gradient(p,h);
    Mat inv=Mat::I();
    for(int t=0;t<iters;t++){
        V step=inv.apply(-1*g);
        for(int j=0;j<n;j++) if(p.x[j]*step[j]>0 && abs(p.x[j])>99.999999999) step[j]=0;
        if(dot(step,g)>=0 || step.norm()<1e-11) break;
        if(t==0 || step.norm()>120) step=unit(step)*70;
        Point q;
        for(double a=1;a>1e-11;a*=.4){
            q=query(p.x+a*step);
            if(q.f<=p.f+1e-4*dot(q.x-p.x,g) && q<p) break;
        }
        if(!(q<p)) break;
        V g2=gradient(q,h),y=g2-g,s=q.x-p.x;
        double sy=dot(s,y);
        if(sy>1e-12*s.norm()*y.norm()){
            if(t==0) inv=Mat::I(sy/y.norm2());
            V z=inv.apply(y);
            inv.rank1(s,s,(1+dot(y,z)/sy)/sy);
            inv.rank1(s,z,-1/sy);
            inv.rank1(z,s,-1/sy);
        }
        p=q;g=g2;
    }
    return p;
}
// Mixed central differences in any orthonormal frame.
Mat hessian(Point p,double h,const Mat& basis=Mat::I(),int m=n){
    Mat H;
    for(int i=0;i<m;i++){
        V a=basis[i]*h;
        H[i][i]=((query(p.x+a).f-p.f)+(query(p.x-a).f-p.f))/(h*h);
        for(int j=0;j<i;j++){
            V b=basis[j]*h;
            double l=query(p.x+a+b).f-query(p.x+a-b).f;
            double r=query(p.x-a+b).f-query(p.x-a-b).f;
            H[i][j]=H[j][i]=(l-r)/(4*h*h);
        }
    }
    return H;
}
Mat accurate(Point p,double h,const Mat& basis=Mat::I(),int m=n){
    Mat H=hessian(p,h,basis,m),h2=hessian(p,h*.5,basis,m);
    for(int i=0;i<m;i++) H[i]=(4*h2[i]-H[i])/3;
    return H;
}
struct Cut {
    V center,axis;
    double radius,change,slope,score;
};
vector<Cut> cuts;
double discontinuity=0;
Point scan(Point p,V u,double step,int keep,double radius=300){
    double l=-min(radius,ray(p.x,-1*u)),r=min(radius,ray(p.x,u));
    int k=max(2,int(ceil((r-l)/step)));
    step=(r-l)/k;
    if(step<1e-9) return p;
    vector<Point> sweep(k+1);
    vector<int> local;
    for(int j=0;j<=k;j++) sweep[j]=query(p.x+u*(l+j*step));
    if(step<1.1 && calls<50000){
        auto d4=[&](int j){
            return sweep[j-2].f-4*sweep[j-1].f+6*sweep[j].f-4*sweep[j+1].f+sweep[j+2].f;
        };
        for(int j=4;j+5<=k;j++){
            double l=d4(j),r=d4(j+1);
            if(l*r>=0 || abs(l+r)>=.25*abs(l-r))continue;
            double score=abs(l-r)/(.002+abs(d4(j-2))+abs(d4(j+3)));
            discontinuity=max(discontinuity,score);
            if(score>1.5){
                double drift=(sweep[j].f-sweep[j-1].f+sweep[j+2].f-sweep[j+1].f)/(2*step);
                cuts.push_back({(sweep[j].x+sweep[j+1].x)*.5,u,step*.5,abs(l-r)*.04,drift,score});
            }
        }
    }
    for(int j=0;j<=k;j++)
        if((j==0 || sweep[j].f<=sweep[j-1].f) && (j==k || sweep[j].f<=sweep[j+1].f)) local.push_back(j);
    sort(local.begin(),local.end(),[&](int a,int b){return sweep[a]<sweep[b];});
    Point result=p;
    for(int j:local){
        double t=l+j*step;
        result=min(result,brent(sweep[j],u,max(l,t-step),min(r,t+step),t));
        if(--keep==0) break;
    }
    return result;
}
Point sweep(Point p,const Mat& basis,double step,int keep,int m=n){
    for(int j=0;j<m;j++) p=scan(p,basis[j],step,keep);
    return p;
}

#include "symmetry.hpp"

// Isotropic rank-based evolution strategy. No fixed coordinate crossover.
Point isotropic(Point p,double sigma,int gens){
    int lambda=6*n,mu=lambda/4;
    vector<Point> trials(lambda);
    V mean=p.x,path;
    for(int g=0;g<gens;g++){
        for(int j=0;j<lambda;j++) trials[j]=query(mean+sigma*gauss());
        nth_element(trials.begin(),trials.begin()+mu,trials.end());
        V next;
        for(int j=0;j<mu;j++){next+=trials[j].x;p=min(p,trials[j]);}
        next=next/mu;
        double c=.28;
        path=(1-c)*path+sqrt(c*(2-c)*mu)*(next-mean)/sigma;
        double ratio=path.norm()/sqrt(n-.5);
        sigma=min(40.,sigma*exp(clamp(.24*(ratio-1.08),-.20,.20)));
        mean=next;
        p=min(p,query(mean));
        if(gens>100 && (g==105 || g==205)){
            if(trace)fprintf(stderr,"scale %d %.5g %.12g\n",calls,sigma,p.f);
            if(sigma<.75) p=min(p,symmetry(query(mean),9.));
        }
        if(sigma<1e-11) break;
    }
    return p;
}

#include "sphere.hpp"
#include "group.hpp"
#include "refine.hpp"
#include "rough.hpp"
#include "balance.hpp"
#include "section.hpp"
#include "explore.hpp"

void optimize(int budget){
    vector<Point> init(2*n);
    for(auto& p:init) p=query(uniform());
    sort(init.begin(),init.end());
    V mean;for(int i=0;i<n;i++) mean+=init[i].x/n;
    Point center=query(mean);
    logstage("initialize");
    Point local=polish(center,12*n);
    logstage("local");
    if(rough(center)) blocks(local,budget);
    Eig e(accurate(center,.025));
    if(trace){for(int i=0;i<n;i++) fprintf(stderr," %.5g",e.val[i]);fprintf(stderr,"\n");}
    int m=n;
    while(m>1 && e.val[m-1]>1e4*max(1.,abs(e.val[0]))) --m;
    if(m<n && e.val[m-1]*1000<e.val[n-1]){
        for(int i=0;i<9;i++){
            stiff(i?best:local,m);
            logstage("low-rank");
        }
    }
    polish(query(uniform()*.65),12*n);
    if(e.val[n-1]>0 && e.val[n-1]<8 && e.val[0]>-2)
        for(int j=0;j<3;j++) polish(query(uniform()*.93),15*n);
    Point s=sweep(center,e.q,3.2,3);
    polish(s,3*n);
    logstage("coarse");
    s=sweep(s,e.q,1.05,2);
    polish(s,3*n);
    logstage("fine");
    // Characterize the landscape by the ratio of long- and short-range
    // curvature variation, using random directions away from the incumbent.
    double rapid=0,slow=0;
    for(int j=0;j<n;j++){
        V u=unit(gauss());
        auto diff=[&](double t){return query(center.x+u*t).f+query(center.x-u*t).f-2*center.f;};
        double z=diff(.25);
        rapid+=abs(diff(.5)-4*z);
        slow+=abs(z);
    }
    double band=rapid/max(slow,1e-15);
    if(trace)fprintf(stderr,"band %.9g\n",band);
    if(band<.00015){
        for(int j=0;j<3;j++)polish(query(uniform()*.8),12*n);
        refine(best,6*n);
        precise(best);
    }
    if(trace)fprintf(stderr,"jump score %.5g\n",discontinuity);
    if(!cuts.empty() && calls<budget*.5){
        auto state=rng;
        auto dist=normal;
        searchSection(budget);
        rng=state;
        normal=dist;
    }
    if(band>=.00015){
        Point z=sweep(center,Mat::I(),.55,4);
        polish(z,2*n);
    }
    if(band>=.001){
        Point q=isotropic(best,18,220);
        refine(q,n);
    }
    explore(center,init,budget);
}
}
void solve(int dim,int budget,unsigned seed){
    hl::n=dim;
    hl::rng.seed(seed);
    hl::trace=getenv("HL_TRACE");
    hl::optimize(budget);
}
