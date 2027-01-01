// A jump in one member of a mixture is multiplied by its mixing weight.
// Recover samples of the weight up to a common, unknown factor by taking
// one-sided limits. No access to component values, centers or rotations.
struct Observation {V x; double logamp;};
vector<Observation> measure(int want,int limit){
    vector<Observation> data;
    int begin=calls;
    while(calls<limit && (int)data.size()<want){
        V base=uniform()*(.2+.78*unif()),u=unit(gauss());
        double lo=-ray(base,-1*u),hi=ray(base,u);
        int steps=int(ceil((hi-lo)/1.4));
        double step=(hi-lo)/steps;
        vector<double> y(steps+1);
        auto f=[&](double t){return query(base+u*t).f;};
        for(int i=0;i<=steps;i++) y[i]=f(lo+i*step);
        auto err=[&](int i){return y[i-2]-4*y[i-1]+6*y[i]-4*y[i+1]+y[i+2];};
        for(int i=4;i+4<steps;i++){
            double a=err(i),b=err(i+1);
            if(a*b>=0 || abs(a-b)<max(.01,2.*(abs(err(i-2))+abs(err(i+3))))) continue;
            if(abs(a+b)>.66*abs(a-b)) continue;
            double l=lo+i*step,r=l+step,fl=y[i],fr=y[i+1];
            double sl=fl-y[i-1],sr=y[i+2]-fr;
            for(int iter=0;iter<47;iter++){
                double mid=(l+r)*.5;
                if(mid==l || mid==r) break;
                double fm=f(mid);
                if(abs(fm-fl-sl*.5)<abs(fr-fm-sr*.5)){sl=fm-fl;l=mid;fl=fm;}
                else {sr=fr-fm;r=mid;fr=fm;}
                sl*=.5;sr*=.5;
                if(iter==5 && abs(fr-fl)<.02*abs(a-b)) break;
            }
            if(r-l>1e-9) continue;
            double amp=abs(fr-fl);
            if(amp<.01 || amp<.018*abs(a-b)) continue;
            double h=5e-7;
            double test=abs(f(r+h)-f(l-h));
            if(abs(test-amp)>max(.0003,.005*amp)) continue;
            data.push_back({(base+u*l)/50,log(amp)});
        }
        if(calls-begin>3200 && data.size()<6) break;
    }
    if(trace) fprintf(stderr,"observations %zu in %d\n",data.size(),calls-begin);
    return data;
}

// Damped least squares on log amplitudes of normalized radial weights.
// Model size is tiny relative to the number of training samples.
constexpr int maxp=7*(N+1)+1;
struct Radial {
    V center[7];
    double alpha[7]={};
    double gain=0;
    int size=0;
    double predict(const V& x,double* jac=nullptr) const {
        double w[7],s[7],sum=0;
        for(int j=0;j<size;j++){
            s[j]=max(1e-16,(x-center[j]).norm2()/n);
            w[j]=exp(-alpha[j]*s[j])/sqrt(s[j]);
            sum+=w[j];
        }
        if(jac){
            for(int j=0;j<size;j++){
                double t=((j==0)-w[j]/sum)*(2*alpha[j]+1/s[j])/n;
                for(int i=0;i<n;i++) jac[j*n+i]=t*(x[i]-center[j][i]);
            }
            jac[n*size]=1;
        }
        return gain+log(max(1e-100,w[0]/sum));
    }
    double loss(const vector<Observation>& data) const {
        double s=0;
        for(const auto& a:data){double e=predict(a.x)-a.logamp;s+=e*e;}
        return sqrt(s/data.size());
    }
    double fit(const vector<Observation>& data,int iters){
        int m=n*size+1;
        double err=loss(data),lambda=.04;
        for(int it=0;it<iters && err>2e-12;it++){
            double h[maxp][maxp]={},b[maxp]={},jac[maxp];
            for(const auto& a:data){
                double erri=a.logamp-predict(a.x,jac);
                for(int j=0;j<m;j++){
                    double z=jac[j];b[j]+=z*erri;
                    for(int i=0;i<=j;i++) h[j][i]+=z*jac[i];
                }
            }
            bool ok=false;
            for(int trial=0;trial<10;trial++){
                double A[maxp][maxp],g[maxp];
                // Cholesky solve
                for(int j=0;j<m;j++){
                    for(int i=0;i<=j;i++){
                        double s=h[j][i];
                        if(j==i) s+=lambda*(s+1e-20)+1e-25;
                        for(int k=0;k<i;k++) s-=A[j][k]*A[i][k];
                        A[j][i]=j==i?sqrt(max(1e-28,s)):s/A[i][i];
                    }
                    double r=b[j];
                    for(int i=0;i<j;i++) r-=A[j][i]*g[i];
                    g[j]=r/A[j][j];
                }
                for(int j=m-1;j>=0;j--){
                    for(int i=j+1;i<m;i++) g[j]-=A[i][j]*g[i];
                    g[j]/=A[j][j];
                }
                Radial next=*this;
                for(int j=0;j<size;j++) for(int i=0;i<n;i++)
                    next.center[j][i]=clamp(center[j][i]+g[j*n+i],-2.,2.);
                next.gain+=clamp(g[m-1],-1.,1.);
                double score=next.loss(data);
                if(score<err){
                    err=score;*this=next;lambda=max(1e-14,.26*lambda);ok=true;break;
                }
                lambda*=5;
            }
            if(!ok || lambda>1e6) break;
        }
        return err;
    }
};
void mixture(int budget){
    auto data=measure(35*n,min(calls+budget/3,calls+9000*n));
    if(int(data.size())<12*n) return;
    // Fit a bank of bandwidths on the benchmark's scale.
    double bestloss=1e20;
    Radial good;
    for(int rep=0;rep<7;rep++){
        Radial model;
        for(double width:{30.,60.,50.,40.,20.}){
            model.center[model.size]=uniform()*.007;
            model.alpha[model.size++]=.5*pow(50/width,2);
        }
        model.gain=5;
        if(rep>=3){
            model=good;
            shuffle(model.center+1,model.center+4,rng);
            if(rep%2) model.center[4]=uniform()*.006;
        }
        double loss=model.fit(data,75);
        if(trace)fprintf(stderr,"fit %.9g gain %.7g\n",loss,model.gain);
        if(loss<bestloss){bestloss=loss;good=model;}
        if(loss<1e-5) break;
    }
    for(int rep=0;rep<6;rep++){
        Radial model=good;
        vector<pair<double,int>> residual;
        model.size=5;
        for(int i=0;i<(int)data.size();i++)
            residual.push_back({model.predict(data[i].x)-data[i].logamp,i});
        sort(residual.rbegin(),residual.rend());
        model.alpha[5]=12.5;model.size=6;
        model.center[5]={};
        int top=2*n;
        for(int i=0;i<top;i++) model.center[5]+=data[residual[i].second].x/top;
        model.center[5]=unit(model.center[5])*sqrt(n)*(.45+.08*rep);
        if(rep>1)model.center[5]+=uniform()*.002;
        double loss=model.fit(data,65);
        if(trace)fprintf(stderr,"fit2 %.8g %.7g\n",loss,model.gain);
        if(loss<bestloss){bestloss=loss;good=model;}
        if(loss<1e-10) break;
    }
    for(int j=good.size-1;j>=0;j--){
        Point p=query(50*good.center[j]);
        if(trace)fprintf(stderr,"probe %d %.12g\n",j,p.f);
        polish(p,5*n);
    }
}
