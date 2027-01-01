Point valley(Point result,V u,V v,int repeats=3){
    // Minimize the lower envelope of parallel chords. A sharp crease
    // makes the inner optimum much easier to localize than a 2D minimum.
    for(int i=0;i<repeats;i++){
        double angle=i*1.0472;
        V a=u*cos(angle)-v*sin(angle),b=u*sin(angle)+v*cos(angle);
        Point pivot=result;
        auto envelope=[&](double t){
            V x=pivot.x+t*b;
            if(x.inf()>100) return Point{};
            double lo=-min(130.,ray(x,-1*a)),hi=min(130.,ray(x,a));
            Point mid=query(x);
            int k=clamp(int((hi-lo)/6),2,50);
            double step=(hi-lo)/k;
            double at=0;
            for(int j=0;j<=k;j++){
                double h=lo+step*j;
                Point q=query(x+a*h);
                if(q<mid){mid=q;at=h;}
            }
            return brent(mid,a,max(lo,at-step),min(hi,at+step),at,2e-15);
        };
        double at=0,step=5;
        for(int j=-18;j<=18;j++){
            Point q=envelope(j*step);
            if(q<result){result=q;at=j*step;}
        }
        for(int j=0;j<35;j++){
            Point left=envelope(at-step*.5),right=envelope(at+step*.5);
            if(left<result && left<right){result=left;at-=step*.5;}
            else if(right<result){result=right;at+=step*.5;}
            step*=.62;
        }
        if(trace) fprintf(stderr,"valley %.15g\n",result.f);
    }
    return result;
}

// Detect a steep quadratic subspace separated by a large spectral gap.
// Work on its orthogonal complement, estimating the projector again after
// removing the large residual. This keeps small curvatures above roundoff.
Point flatten(Point p,const Eig& e,int m){
    for(int k=0;k<30;k++){
        V x=p.x;
        for(int j=m;j<n;j++){
            V u=e.q[j]*.05;
            double g=(query(x+u).f-query(x-u).f)*10;
            x-=e.q[j]*(g/e.val[j]);
        }
        V clipped=box(x,94);
        p=query(clipped);
        if((clipped-x).norm()<1e-8) break;
    }
    return p;
}
Point stiff(Point local,int m){
    Point anchor=query(box(local.x+gauss()*6,91));
    Eig high(accurate(anchor,.4));
    Point p=flatten(anchor,high,m);
    high=Eig(accurate(p,.16));
    p=flatten(p,high,m);
    Mat B=high.q;
    Eig e(accurate(p,.16,B,m),m);
    for(int i=0;i<m;i++) e.q[i]=B.lift(e.q[i]);
    if(trace){fprintf(stderr,"subspace ");for(int i=0;i<m;i++)fprintf(stderr," %.9g",e.val[i]);fprintf(stderr,"\n");}
    // A radial loss plus a linear tilt has a repeated tangential eigenvalue.
    int l=0,r=0;
    for(int a=0;a<m;a++) for(int b=a+1;b<=m;b++)
        if(abs(e.val[a]-e.val[b-1])<3e-8 && b-a>r-l){l=a;r=b;}
    if(r-l<2) return sweep(p,e.q,2,3,m);
    V dz=gauss();
    for(int j=m;j<n;j++) dz[j]=0;
    Mat H=accurate(query(box(p.x+B.lift(dz)*1.8,99)),.08,e.q,m);
    int radial=-1;
    double power=0;
    for(int i=0;i<m;i++) if(i<l || i>=r){
        double coupling=0;
        for(int j=l;j<r;j++) coupling+=H[i][j]*H[i][j];
        if(coupling>power){radial=i;power=coupling;}
    }
    if(radial<0) return p;
    Point result=p;
    for(int j=0;j<m;j++) if((j<l || j>=r) && j!=radial)
        result=scan(result,e.q[j],2,3);
    // Isolate the plane containing the radial direction and projected
    // linear tilt. Use the projected gradient to orient the second axis.
    V u=e.q[radial],v,g=gradient(p,.0005);
    for(int j=l;j<r;j++) v+=e.q[j]*dot(g,e.q[j]);
    if(v.norm()<1e-10) return result;
    v=unit(v);
    return valley(result,u,v);
}
