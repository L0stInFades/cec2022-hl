// A jump in one member of a mixture is multiplied by its mixing weight.
// Recover samples of the weight up to a common, unknown factor by taking
// one-sided limits. No access to component values, centers or rotations.
struct Observation {V x; double logamp;};
vector<Observation> measure(int want,int limit,const V* focus=nullptr){
    vector<Observation> data;
    int begin=calls;
    while(calls<limit && (int)data.size()<want){
        V base=uniform()*(.2+.78*unif()),u=unit(gauss());
        if(focus) base=box(*focus+gauss()*(5.+13*unif()),94);
        double lo=-ray(base,-1*u),hi=ray(base,u);
        if(focus){lo=max(lo,-65.);hi=min(hi,65.);}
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
        if(calls-begin>3600 && (data.size()<2 || (calls-begin>9000 && data.size()<10))) break;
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
    bool contrast=false;
    double predict(const V& x,double* jac=nullptr) const {
        double w[7],s[7],sum=0;
        for(int j=0;j<size;j++){
            s[j]=max(1e-16,(x-center[j]).norm2()/n);
            w[j]=exp(-alpha[j]*s[j])/sqrt(s[j]);
            sum+=w[j];
        }
        double rest=0;
        for(int i=1;i<size;i++) rest+=w[i];
        if(jac){
            for(int j=0;j<size;j++){
                double factor=contrast ? (j==0 ? 1. : -w[j]/max(1e-40,rest)) : ((j==0)-w[j]/sum);
                double t=factor*(2*alpha[j]+1/s[j])/n;
                for(int i=0;i<n;i++) jac[j*n+i]=t*(x[i]-center[j][i]);
            }
            jac[n*size]=contrast ? 0 : 1;
        }
        if(contrast) return log(max(1e-50,w[0]))-log(max(1e-50,rest));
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
            if(err<1e-8)p=ridge(p);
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
        vector<Observation> ratios;
        for(auto a:data) if(peak-a.logamp>1e-6){
            a.logamp=-log(expm1(peak-a.logamp));
            ratios.push_back(a);
        }
        for(int j=0;j<5;j++){
            auto a=dictionary({20,10,10},peak);
            if((int)ratios.size()>4*n){
                a.contrast=true;
                a.fit(ratios,35);
                a.contrast=false;
            }
            double loss=a.fit(data,38);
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
    for(int rep=0;rep<12;rep++){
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
    // Assignment of the broad terms is ambiguous. Repair a local fit by
    // matching pairs of inferred sites to alternative bandwidths.
    for(int pass=0;pass<3 && bestloss>.0001;pass++){
        double before=bestloss;
        auto source=good;
        for(int i=1;i<4;i++) for(int j=i+1;j<5;j++){
            auto model=source;
            swap(model.center[i],model.center[j]);
            double loss=model.fit(data,35);
            if(loss<bestloss){bestloss=loss;good=model;}
        }
        if(trace)fprintf(stderr,"reassign %.8g -> %.8g\n",before,bestloss);
        if(bestloss>.99*before)break;
    }
    Radial coarse=good;
    vector<pair<double,Radial>> hypotheses;
    // Fit the broad terms on inliers. Where a narrow basin contributes,
    // the measured jump is smaller than predicted by the coarse model.
    for(int rep=0;rep<12;rep++){
        vector<pair<double,int>> residuals;
        for(int i=0;i<(int)data.size();i++)
            residuals.emplace_back(abs(coarse.predict(data[i].x)-data[i].logamp),i);
        sort(residuals.begin(),residuals.end());
        vector<Observation> trimmed;
        for(int j=0;j<int(data.size()*(rep<3?.86:.72));j++)
            trimmed.push_back(data[residuals[j].second]);
        coarse.fit(trimmed,8);
        if(rep!=0 && rep!=3 && rep!=7 && rep!=11)continue;
        for(int top:{n+5,3*n,6*n}){
            Radial model=coarse;
            model.center[5]=residual_center(model,data,top);
            model.alpha[5]=12.5;model.size=6;
            double loss=model.fit(data,30);
            hypotheses.emplace_back(loss,model);
            if(trace)fprintf(stderr,"fine-fit %.8g %.7g\n",loss,model.gain);
            if(loss<bestloss){bestloss=loss;good=model;}
            if(loss<1e-10)break;
        }
        if(bestloss<1e-10)break;
    }
    // Re-measure around an uncertain narrow term. A small residual far
    // from its support can still correspond to a poorly located basin.
    sort(hypotheses.begin(),hypotheses.end(),[](auto& a,auto& b){return a.first<b.first;});
    vector<V> visited;
    for(auto& [loss,model]:hypotheses){
        if(bestloss<5e-13 || (int)visited.size()>=3 || calls>.81*budget) break;
        V focus=50*model.center[5];
        if(any_of(visited.begin(),visited.end(),[&](V v){return (v-focus).norm()<20;}))continue;
        visited.push_back(focus);
        auto local=measure(6*n,min(calls+1600*n,int(.87*budget)),&focus);
        if((int)local.size()<=n) continue;
        data.insert(data.end(),local.begin(),local.end());
        bestloss=good.fit(data,35);
        for(int r=0;r<min(5,int(hypotheses.size())) && bestloss>5e-13;r++){
            auto trial=hypotheses[r].second;
            double e=trial.fit(data,35);
            if(e<bestloss){bestloss=e;good=trial;}
        }
        if(trace)fprintf(stderr,"focused %.6g\n",bestloss);
    }
    probeCenters(good,bestloss);
    if(preverr<.02)probeCenters(alt,preverr);
}
