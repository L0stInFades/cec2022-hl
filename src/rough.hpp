// Estimate directions with nonsmooth, scale-persistent slope changes.
// Compare slopes before and after a micro-perturbation at many different
// locations. Smooth variation is suppressed by a second difference.
int rough_space(Point start,Mat& B){
    int k=n;
    for(int rep=0;rep<8;rep++){
        Mat cov;
        double roughStep=rep==0 ? 1e-8 : 3e-9;
        double otherStep=min(.00008,roughStep*pow(9.,rep));
        for(int sample=0;sample<2*n;sample++){
            V x=box(start.x+gauss()*2,99),u=gauss()*.000016;
            V diff;
            for(int i=0;i<n;i++){
                double h=(i<k?roughStep:otherStep);
                V v=B[i]*h;
                auto slope=[&](V a){return (query(a+v).f-query(a-v).f)/h;};
                diff[i]=slope(x+u)+slope(x-u)-2*slope(x);
            }
            cov.rank1(diff,diff,1.);
        }
        Eig ev(cov);
        Mat next;
        double maxratio=0;
        for(int i=0;i<n;i++){
            next[i]=B.lift(ev.q[n-1-i]);
            if(rep<=1 && i<n/2 && ev.val[n-1-i]>ev.val[n-1]*.002){
                double ratio=ev.val[n-1-i]/max(ev.val[n-2-i],1e-20);
                if(ratio>maxratio){k=i+1;maxratio=ratio;}
            }
        }
        B=next;
        if(trace){
            fprintf(stderr,"rough %d %d",rep,k);
            for(int j=0;j<n;j++) fprintf(stderr," %.2g",sqrt(max(0.,ev.val[n-1-j])));
            fprintf(stderr,"\n");
        }
        if(rep==0 && (maxratio<5 || ev.val[n-1]<.0005)) return 0;
    }
    return k;
}
bool rough(Point p){
    double r=0;
    for(int i=0;i<6;i++){
        V u=.0002*unit(gauss());
        double s=query(p.x+u).f+query(p.x-u).f-2*p.f;
        double t=query(p.x+2*u).f+query(p.x-2*u).f-2*p.f;
        r+=abs(4*s-t);
    }
    return r>1e-6;
}
// Simultaneous subspaces: the eigenvectors of one random linear
// combination are grouped by coupling under independent probes.
vector<Frame> partition(Point p,Mat B,int m){
    constexpr int count=4;
    Mat h[count],mix;
    for(int r=0;r<count;r++){
        h[r]=accurate(query(box(p.x+gauss()*(1+r),95)),.015,B,m);
        double w=0;
        for(int j=0;j<m;j++) w+=h[r][j].norm2();
        for(int j=0;j<m;j++) mix[j]+=h[r][j]/sqrt(w+1e-20);
    }
    Eig e(mix,m);
    Mat power;
    for(auto& x:h) for(int i=0;i<m;i++){
        V y=x.apply(e.q[i]);
        for(int j=0;j<m;j++) power[i][j]=max(power[i][j],abs(dot(e.q[j],y)));
    }
    int id[N];
    for(int i=0;i<m;i++) id[i]=i;
    for(int i=0;i<m;i++) for(int j=0;j<i;j++){
        if((power[i][i]<.06 && power[j][j]<.06) ||
           power[i][j]>max(.003,.001*sqrt(power[i][i]*power[j][j]))){
            int t=id[i];
            for(int z=0;z<m;z++) if(id[z]==t) id[z]=id[j];
        }
    }
    vector<Frame> a;
    for(int i=0;i<m;i++) if(id[i]==i){
        Frame group;
        for(int j=0;j<m;j++) if(id[j]==i) group.push_back(B.lift(e.q[j]));
        a.push_back(group);
    }
    a.push_back(Frame(B.a+m,B.a+n));
    return a;
}
void blocks(Point p,int budget){
    Mat B=Mat::I();
    int k=rough_space(p,B);
    if(!k) return;
    rotate(B.a,B.a+k,B.a+n);
    auto groups=partition(p,B,n-k);
    if(trace){
        fprintf(stderr,"groups:");
        for(auto& g:groups) fprintf(stderr," %zu",g.size());
        fprintf(stderr,"\n");
    }
    for(auto& g:groups) if(g.size()==1) p=scan(p,g[0],1.5,4);
    for(int rep=0;rep<5 && calls<budget*.92;rep++){
        for(auto& g:groups){
            if(g.size()==1){p=scan(p,g[0],1.5,3);continue;}
            Point q=p;
            if(rep==0) for(V v:g) p=scan(p,v,2,2);
            if(g.size()<=6 && rep==0) p=periodic(p,g);
            p=differential(p,g,2000+1500*g.size(),rep%2?5:55);
            p=simplex(p,g,.02,1e-12);
            if(trace) fprintf(stderr,"%d  g%zu  %.12g   delta %.8g\n",calls,g.size(),p.f,p.f-q.f);
        }
        logstage("blocks");
    }
}
