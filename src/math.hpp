#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <random>
#include <vector>
#include <cstdio>
#include <cstdlib>

namespace hl {
using namespace std;
constexpr int N=20;
inline int n;
struct V {
    double a[N]={};
    double& operator[](int j){return a[j];}
    double operator[](int j) const {return a[j];}
    V& operator+=(const V& b){for(int j=0;j<n;++j) a[j]+=b[j];return *this;}
    V& operator-=(const V& b){for(int j=0;j<n;++j) a[j]-=b[j];return *this;}
    V& operator*=(double b){for(int j=0;j<n;++j) a[j]*=b;return *this;}
    double norm2() const {return inner_product(a,a+n,a,0.);}
    double norm() const {return sqrt(norm2());}
    double inf() const {double r=0;for(int i=0;i<n;i++) r=max(r,abs(a[i]));return r;}
};
inline V operator+(V a,const V& b){return a+=b;}
inline V operator-(V a,const V& b){return a-=b;}
inline V operator*(V a,double b){return a*=b;}
inline V operator*(double b,V a){return a*=b;}
inline V operator/(V a,double b){return a*=1/b;}
inline double dot(const V& a,const V& b){return inner_product(a.a,a.a+n,b.a,0.);}
inline V unit(V a){return a/max(1e-100,a.norm());}
inline V axis(int i){V a;a[i]=1;return a;}
inline V box(V x,double r=100){for(int j=0;j<n;++j) x[j]=clamp(x[j],-r,r);return x;}
inline double ray(const V& x,const V& d){
    double t=1e20;
    for(int j=0;j<n;j++) if(abs(d[j])>1e-16) t=min(t,(copysign(100.,d[j])-x[j])/d[j]);
    return t;
}
struct Mat {
    V a[N];
    V& operator[](int i){return a[i];}
    const V& operator[](int i) const {return a[i];}
    V apply(const V& x) const {V y; for(int i=0;i<n;i++) y[i]=dot(x,a[i]);return y;}
    V lift(const V& x) const {V y; for(int i=0;i<n;i++) y+=a[i]*x[i];return y;}
    void rank1(const V& x,const V& y,double w){
        for(int i=0;i<n;i++) a[i]+=y*(w*x[i]);
    }
    static Mat I(double scale=1) {Mat m;for(int i=0;i<n;i++) m[i][i]=scale;return m;}
};
// Symmetric Jacobi eigendecomposition. Store eigenvectors by row.
struct Eig {
    V val;
    Mat q=Mat::I();
    explicit Eig(Mat h,int m=n){
        for(int it=0;it<32;it++){
            int changes=0;
            for(int i=0;i<m;i++) for(int j=i+1;j<m;j++){
                double b=h[i][j];
                if(abs(b)<=2e-16*(abs(h[i][i])+abs(h[j][j]))+1e-100) continue;
                double r=(h[j][j]-h[i][i])/(2*b);
                double t=copysign(1.,r)/(abs(r)+sqrt(r*r+1));
                double c=1/sqrt(1+t*t),s=c*t;
                h[i][i]-=t*b;h[j][j]+=t*b;
                h[i][j]=h[j][i]=0;
                V temp=c*q[i]-s*q[j];q[j]=s*q[i]+c*q[j];q[i]=temp;
                for(int k=0;k<m;k++) if(k!=i && k!=j){
                    double u=h[i][k],v=h[j][k];
                    h[k][i]=h[i][k]=c*u-s*v;
                    h[k][j]=h[j][k]=s*u+c*v;
                }
                changes++;
            }
            if(!changes) break;
        }
        for(int i=0;i<m;i++) val[i]=h[i][i];
        for(int i=0;i<m;i++) for(int j=i+1;j<m;j++) if(val[i]>val[j]){
            swap(q[i],q[j]);swap(val[i],val[j]);
        }
    }
};
}
