// Detect a persistent discontinuity and test if it is locally planar.
// All samples on both sides of a boundary are actual objective calls.
struct Section {
    V origin,normal;
    Mat basis;
    double strength=0;
    bool locate(V x,V dir,double radius,V& answer,double minGap){
        double l=-radius,r=radius;
        auto f=[&](double t){return query(x+t*dir).f;};
        double a=f(l),b=f(r);
        for(int i=0;i<52;i++){
            double t=.5*(l+r);
            if(t==l || t==r) break;
            double y=f(t);
            if(abs(y-a)<abs(y-b)){l=t;a=y;}
            else {r=t;b=y;}
            if(i==12 && abs(a-b)<minGap)return false;
        }
        answer=x+(.5*(l+r))*dir;
        strength=abs(a-b);
        return strength>minGap;
    }
    double contrast(V x) const {
        V h=normal*1e-8;
        double a=query(x+h).f-query(x-h).f;
        double b=query(x+2*h).f-query(x-2*h).f;
        return log(max(1e-14,abs(2*a-b)));
    }
    void frame(){
        V v=unit(normal+axis(n-1)*copysign(1.,normal[n-1]));
        for(int j=0;j<n-1;j++)basis[j]=axis(j)-v*(2*v[j]);
        basis[n-1]=normal;
    }
    bool orient(V p,V u,double gap){
        V slope;
        for(int i=0;i<n;i++){
            V y,x=p+.007*axis(i);
            if(!locate(x,u,.12,y,gap*.4))return false;
            slope[i]=dot(x-y,u)/.007;
        }
        if(slope.norm()<.85 || slope.norm()>14)return false;
        normal=unit(slope);
        frame();
        V center=normal*dot(p,normal);
        if(!locate(center,normal,5e-6,origin,.01))return false;
        double peak=strength;
        V correction;
        for(int i=0;i<n-1;i++){
            V y,x=origin+12*basis[i];
            if(!locate(x,normal,1e-6,y,peak*.01))return false;
            correction+=basis[i]*(dot(x-y,normal)/12.);
        }
        normal=unit(normal+correction);
        origin=normal*dot(origin,normal);
        frame();
        strength=exp(contrast(origin));
        return abs(strength/peak-1)<1e-6;
    }
    bool find(int limit){
        while(calls<limit){
            V u=unit(gauss());
            V x=uniform()*.055;
            double h=.85;
            vector<double> line;
            vector<pair<double,int>> peaks;
            for(int j=-84;j<=84;j++)line.push_back(query(x+u*(h*j)).f);
            for(int i=1;i<167;i++){
                double jump=abs(line[i+1]-line[i]);
                double sides=abs(line[i]-line[i-1])+abs(line[i+2]-line[i+1]);
                if(jump>2*sides+.1)peaks.emplace_back(jump/(sides+.02),i);
            }
            sort(peaks.rbegin(),peaks.rend());
            for(auto [score,i]:peaks){
                V p;
                if(!locate(x+u*(h*(i-83.5)),u,h*.5,p,.35*abs(line[i+1]-line[i])))continue;
                if(orient(p,u,strength)){
                    if(trace)fprintf(stderr,"plane %d %.7g %.6g\n",calls,origin.norm(),strength);
                    return true;
                }
                if(calls>=limit)break;
            }
        }
        return false;
    }

    Mat curvature(V x,double h){
        Mat H;
        double base=contrast(x);
        for(int j=0;j<n-1;j++){
            V b=h*basis[j];
            H[j][j]=(contrast(x+b)+contrast(x-b)-2*base)/(h*h);
            for(int i=0;i<j;i++){
                V a=h*basis[i];
                double s=contrast(x+a+b)-contrast(x+a-b)-contrast(x-a+b)+contrast(x-a-b);
                H[i][j]=H[j][i]=s/(4*h*h);
            }
        }
        return H;
    }
    // Remove isotropic curvature by contrasting two tangential axes.
    // The derivative of this anisotropy points toward localized features.
    V skew(V x,V u,V q,double h){
        V g,a=h*u,b=h*q;
        auto quad=[&](V y){return contrast(y+a)+contrast(y-a)-contrast(y+b)-contrast(y-b);};
        for(int i=0;i<n-1;i++){
            V v=basis[i];
            v-=dot(v,u)*u+dot(v,q)*q;
            g+=basis[i]*(quad(x+h*v)-quad(x-h*v));
        }
        double along=contrast(x+2*a)-contrast(x-2*a)+4*(contrast(x+a)-contrast(x-a))
            -3*(contrast(x+a+b)+contrast(x+a-b)-contrast(x-a+b)-contrast(x-a-b));
        g+=u*along;
        return g/(2*h*h*h);
    }
    vector<V> directions(V x){
        Mat H=curvature(x,1.),half=curvature(x,.5);
        for(int i=0;i<n;i++)H[i]=(4*half[i]-H[i])/3;
        Eig ev(H,n-1);
        int k=0;
        for(int j=1;j<n-2;j++)if(ev.val[j+1]-ev.val[j]<ev.val[k+1]-ev.val[k])k=j;
        double base=(ev.val[k]+ev.val[k+1])*.5;
        if(trace){fprintf(stderr,"curv %.5g:",base);for(int i=0;i<n-1;i++)fprintf(stderr," %.4g",ev.val[i]-base);fprintf(stderr,"\n");}
        vector<V> rays;
        V q=basis.lift(ev.q[k]);
        for(int j=0;j<n-1;j++){
            double e=ev.val[j]-base;
            if(abs(e)<max(2e-12,3*(ev.val[k+1]-ev.val[k])))continue;
            V u=basis.lift(ev.q[j]);
            V grad=skew(x,u,q,2.5)/e;
            if(trace)fprintf(stderr,"anisotropy %d %.7g %.7g %.7g\n",j,e,grad.norm(),dot(grad,u));
            rays.push_back(grad);
        }
        return rays;
    }
};

// Inspect the plane spanned by a candidate direction and the normal.
// Actual function values decide which neighborhoods to improve.
Point survey(V u,V v){
    Point p;
    for(double t=0;t<=80*sqrt(n);t+=6.0){
        for(int j=-25;j<=25;j++){
            V x=t*u+6.*j*v;
            if(x.inf()<99.8)p=min(p,query(x));
        }
    }
    return p;
}
void searchSection(int budget){
    Section sec;
    if(!sec.find(calls+4200))return;
    auto grads=sec.directions(sec.origin);
    sort(grads.begin(),grads.end(),[](V x,V y){return x.norm2()>y.norm2();});
    Frame full;
    for(int j=0;j<n;j++)full.push_back(axis(j));
    for(int j=0;j<min(3,int(grads.size())) && calls<.8*budget;j++){
        Point p=survey(unit(grads[j]),sec.normal);
        if(trace)fprintf(stderr,"survey %d %d %.9g %.12g\n",j,calls,grads[j].norm(),p.f);
        p=min(p,refine(p,8*n));
        if(trace)fprintf(stderr,"descend %d %.12g\n",calls,p.f);
        if(j==0 || p.f<best.f+1e-3)p=balance(p);
        for(double h:{1.,.1,.001,1e-6,1e-10})p=simplex(p,full,h,1e-15);
        if(trace)fprintf(stderr,"settled %d %.15g\n",calls,p.f);
    }
}
