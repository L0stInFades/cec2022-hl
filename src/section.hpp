// Detect a persistent discontinuity and test if it is locally planar.
// All samples on both sides of a boundary are actual objective calls.
struct Section {
    V origin,normal;
    Mat basis;
    double strength=0;
    bool locate(V x,V dir,double radius,V& answer,double minGap,double drift=0){
        double l=-radius,r=radius;
        auto f=[&](double t){return query(x+t*dir).f-drift*t;};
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
    bool find(int limit,bool wide=false){
        while(calls<limit){
            V u=unit(gauss());
            V x=uniform()*(wide?.45:.055);
            double h=.85;
            vector<double> line;
            vector<pair<double,int>> peaks;
            for(int j=-84;j<=84;j++)line.push_back(query(x+u*(h*j)).f);
            auto d4=[&](int j){
                return line[j-2]-4*line[j-1]+6*line[j]-4*line[j+1]+line[j+2];
            };
            for(int i=4;i<163;i++){
                double a=d4(i),b=d4(i+1);
                double sides=abs(d4(i-2))+abs(d4(i+3));
                if(a*b<0 && abs(a+b)<.25*abs(a-b) && abs(a-b)>4*sides+.06)
                    peaks.emplace_back(abs(a-b)/(sides+.03),i);
            }
            sort(peaks.rbegin(),peaks.rend());
            for(auto [score,i]:peaks){
                V p;
                double drift=(line[i]-line[i-1]+line[i+2]-line[i+1])/(2*h);
                if(!locate(x+u*(h*(i-83.5)),u,h*.5,p,abs(d4(i)-d4(i+1))*.05,drift))continue;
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
        // A nearly isotropic subspace is needed for the control axis.
        double spread=ev.val[n-2]-ev.val[0];
        if(spread<1e-10 || ev.val[k+1]-ev.val[k]>1e-5*spread)return {};
        int features=0;
        for(int i=0;i<n-1;i++)features+=abs(ev.val[i]-base)>1e-4*spread;
        if(features<4)return {};
        vector<V> rays;
        V q=basis.lift(ev.q[k]);
        for(int j=0;j<n-1;j++){
            double e=ev.val[j]-base;
            if(abs(e)<max(2e-12+1e-10/strength,8*(ev.val[k+1]-ev.val[k])))continue;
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
Point survey(V u,V v,V origin){
    Point p;
    for(double t=0;t<=100*sqrt(n);t+=7.){
        for(int j=-23;j<=23;j++){
            V x=origin+t*u+7.*j*v;
            if(x.inf()<99.8)p=min(p,query(x));
        }
    }
    return p;
}
bool sectionPasses(int budget,bool quick){
    // A weak contrast on one section need not persist on others.
    // Repeated planes can still expose a different direction when we
    // change the observation point within the tangent space.
    vector<pair<V,V>> seen;
    for(int round=0;round<10 && calls<.65*budget;round++){
        Section sec;
        if(!sec.find(calls+(quick && !round ? 420:3500))){
            if(quick && !round)return false;
            if(!sec.find(calls+8500,true))return false;
        }
        bool duplicate=false;
        for(auto& [direction,position]:seen){
            if(abs(dot(direction,sec.normal))>1.-1e-9 &&
               (position-sec.origin).norm()<1e-5)duplicate=true;
        }
        V offset;
        if(duplicate || round>=3){
            V a=gauss();
            offset=unit(a-dot(a,sec.normal)*sec.normal)*(17*sqrt(n));
            if((sec.origin+offset).inf()>85)offset*=-.7;
            if((sec.origin+offset).inf()>85)continue;
        }
        if(!duplicate)seen.emplace_back(sec.normal,sec.origin);
        auto grads=sec.directions(sec.origin+offset);
        sort(grads.begin(),grads.end(),[](V x,V y){return x.norm2()>y.norm2();});
        if(grads.empty()){
            if(round==0)return true;
            continue;
        }
        if(grads[0].norm()*sqrt(n)<.085){
            if(quick)return false;
            continue;
        }
        for(int j=0;j<min(3,int(grads.size())) && calls<.7*budget;j++){
            Point prev=best;
            Point p=survey(unit(grads[j]),sec.normal,offset);
            if(trace)fprintf(stderr,"survey %d %d %.9g %.12g\n",j,calls,grads[j].norm(),p.f);
            p=min(p,refine(p,8*n));
            if(trace)fprintf(stderr,"descend %d %.12g\n",calls,p.f);
            if(best<prev || p.f<best.f+1e-6)p=balance(best);
            else if(j==0 || p.f<prev.f+.05*abs(prev.f))p=balance(p);
            if(trace)fprintf(stderr,"settled %d %.15g\n",calls,p.f);
        }
        if(quick)return false;
    }
    return true;
}

// Use a separate random stream without perturbing the fallback search.
bool searchSection(int budget,bool quick){
    auto state=rng;
    auto dist=normal;
    rng.seed(rng() ^ (quick ? 0x623b61daU : 0x5fda10a2U));
    normal.reset();
    bool checked=sectionPasses(budget,quick);
    rng=state;
    normal=dist;
    return checked;
}
