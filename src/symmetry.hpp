// Near an approximately centrally symmetric optimum the residuals
// f(c+u)-f(c-u) are smooth, even on a sharply corrugated objective.
// A small overdetermined system can locate c without differentiating the
// cusp at c itself. Reject models that fail a direct value comparison.
Point symmetry(Point p,double radius){
    vector<V> offsets;
    for(int j=0;j<2*n;j++){
        V u=gauss()*radius;
        for(int i=0;i<n;i++) u[i]=clamp(u[i],-.94*(100-abs(p.x[i])),.94*(100-abs(p.x[i])));
        offsets.push_back(u);
    }
    auto residual=[&](V x,V u){return query(x+u).f-query(x-u).f;};
    auto loss=[&](V x){
        double s=0;for(V u:offsets){double e=residual(x,u);s+=e*e;}
        return s;
    };
    double err=loss(p.x);
    V x=p.x;
    for(int it=0;it<6 && err>0;it++){
        Mat normal;
        V rhs;
        for(V u:offsets){
            double r=residual(x,u);
            V a;
            double h=1e-6*radius;
            for(int j=0;j<n;j++) a[j]=(residual(x+h*axis(j),u)-r)/h;
            normal.rank1(a,a,1);
            rhs+=r*a;
        }
        Eig ev(normal);
        V d=ev.q.apply(rhs);
        for(int j=0;j<n;j++) d[j]/=max(1e-25,ev.val[j]+1e-9*ev.val[n-1]);
        x-=ev.q.lift(d);
        if(x.inf()>100) break;
        double s=loss(x);
        if(trace) fprintf(stderr,"sym %.4g %.3g\n",err,s/max(err,1e-30));
        if(s>.5*err) break;
        err=s;
        p=min(p,query(x));
    }
    return p;
}
