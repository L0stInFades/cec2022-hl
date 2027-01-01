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
// Infer a missing localized weight by inverting the residual amplitude
// under the coarser fit, then regress its squared distance on position.
V residual_center(const Radial& model,const vector<Observation>& data,int top){
    vector<pair<double,int>> errors;
    for(int i=0;i<(int)data.size();i++)
        errors.push_back({model.predict(data[i].x)-data[i].logamp,i});
    sort(errors.rbegin(),errors.rend());
    V sum,rhs;
    Mat normal;
    double total=0;
    int k=0;
    for(auto [err,i]:errors){
        if(k>=top || err<=0) break;
        V x=data[i].x;
        double den=0;
        for(int j=0;j<model.size;j++){
            double sq=(x-model.center[j]).norm2()/n;
            den+=exp(-model.alpha[j]*sq)/sqrt(max(1e-15,sq));
        }
        double logw=log(den*expm1(err)),lo=0,hi=12;
        for(int it=0;it<50;it++){
            double r=(lo+hi)*.5;
            if(-12.5*r-.5*log(r)>logw)lo=r;else hi=r;
        }
        double value=(x.norm2()-n*lo)*.5;
        total+=value; sum+=x; rhs+=x*value;
        normal.rank1(x,x,1); k++;
    }
    if(k<=n) return uniform()*.006;
    normal.rank1(sum,sum,-1./k);rhs-=sum*(total/k);
    Eig e(normal);
    V z=e.q.apply(rhs);
    for(int i=0;i<n;i++)z[i]/=max(1e-12,e.val[i]+.005*e.val[n-1]);
    return box(e.q.lift(z),1.75);
}
void probeCenters(const Radial& model,double err){
    vector<Point> ps;
    for(int i=0;i<model.size;i++) ps.push_back(query(50*model.center[i]));
    sort(ps.begin(),ps.end());
    for(Point p:ps){
        if(trace) fprintf(stderr,"probe %.11g loss %.4g\n",p.f,err);
        if(err<1e-6 && p.f<=best.f){
            Frame full;
            for(int j=0;j<n;j++)full.push_back(axis(j));
            for(double h:{.001,1e-6,1e-9,1e-12})p=simplex(p,full,h,1e-15);
        }
        polish(p,5*n);
    }
}
Radial dictionary(initializer_list<double> widths,double gain){
    Radial model;
    for(double width:widths){
        model.center[model.size]=uniform()*.007;
        model.alpha[model.size++]=.5*pow(50/width,2);
    }
    model.gain=gain;
    return model;
}
void mixture(int budget){
    auto data=measure(32*n,min(calls+budget/3,calls+9000*n));
    if(int(data.size())<10*n) return;
    // Fit bandwidths from coarse to fine. The only inputs to the model
    // selection are the measured discontinuities and the residual norm.
    double bestloss=1e20;
    Radial good;
    double peak=-1e30;int near=0;
    for(auto& obs:data) peak=max(peak,obs.logamp);
    for(auto& obs:data) near+=obs.logamp>peak-1e-4;
    if(near>int(data.size()/6)){
        for(int j=0;j<3;j++){
            auto a=dictionary({20,10,10},peak);
            double loss=a.fit(data,45);
            if(trace)fprintf(stderr,"narrow %.5g\n",loss);
            if(loss<bestloss){bestloss=loss;good=a;}
            if(loss<1e-8)break;
        }
        probeCenters(good,bestloss);
        return;
    }
    for(int j=0;j<3;j++){
        auto a=dictionary({20,20,30,30,20},peak+.8);
        double loss=a.fit(data,38);
        if(trace)fprintf(stderr,"medium %.5g\n",loss);
        if(loss<bestloss){bestloss=loss;good=a;}
        if(loss<1e-7 || loss>.05)break;
    }
    if(bestloss<.001){probeCenters(good,bestloss);return;}
    auto alt=good;
    double preverr=bestloss;
    bestloss=1e20;
    for(int rep=0;rep<11;rep++){
        auto model=dictionary({30,60,50,40,20},peak+1);
        if(rep>=4){
            model=good;
            if(rep%2)shuffle(model.center+1,model.center+4,rng);
            if(rep%3!=0)model.center[4]=uniform()*.006;
            if(rep%3==0)swap(model.center[1+rep%3],model.center[2+rep%2]);
        }
        double loss=model.fit(data,45);
        if(loss<bestloss){bestloss=loss;good=model;}
        if(loss<1e-5) break;
    }
    for(int rep=0;rep<5;rep++){
        Radial model=good;
        model.size=5;
        model.center[5]=residual_center(model,(data),n*(2+rep));
        model.alpha[5]=12.5;model.size=6;
        if(rep>1)model.center[5]+=uniform()*.002;
        double loss=model.fit(data,50);
        if(trace)fprintf(stderr,"fit2 %.8g %.7g\n",loss,model.gain);
        if(loss<bestloss){bestloss=loss;good=model;}
        if(loss<1e-10) break;
    }
    probeCenters(good,bestloss);
    if(preverr<.02)probeCenters(alt,preverr);
}
