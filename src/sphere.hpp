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
    Mat H=accurate(query(box(p.x+B.lift(B.apply(gauss()))*2,99)),.08,e.q,m);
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
    // linear tilt. Recover the center from tangential curvatures and slopes.
    V u=e.q[radial],v,g=gradient(p,.0005);
    for(int j=l;j<r;j++) v+=e.q[j]*dot(g,e.q[j]);
    if(v.norm()<1e-10) return result;
    v=unit(v);
    V w;
    for(int j=l;j<r;j++){
        V tmp=e.q[j]-v*dot(e.q[j],v);
        if(tmp.norm()>w.norm()) w=tmp;
    }
    w=unit(w);
    auto slope=[&](Point a,V b){
        auto d=[&](double h){return (query(a.x+h*b).f-query(a.x-h*b).f)/(2*h);};
        return (4*d(.015)-d(.03))/3;
    };
    auto curvature=[&](Point a){
        auto diff=[&](double h){return ((query(a.x+h*w).f-a.f)+(query(a.x-h*w).f-a.f))/(h*h);};
        return (4*diff(.16)-diff(.32))/3;
    };
    auto grad=[&](Point a){return u*slope(a,u)+v*slope(a,v);};
    V g0=grad(p);
    double c0=curvature(p);
    for(double h:{-12.,12.,-5.,5.}){
        Point t=query(p.x+u*copysign(min(abs(h),.8*ray(p.x,u*copysign(1.,h))),h));
        double c1=curvature(t);
        if(abs(c1-c0)<1e-10) continue;
        V off=(g0-grad(t)+c1*(t.x-p.x))/(c1-c0);
        V downhill=-1*unit(g0+c0*off);
        if(off.norm()>300) continue;
        V x=result.x+off;
        if(x.inf()>=99.99) continue;
        double lim=min(280.,ray(x,downhill));
        Point q=brent(query(x),downhill,0,lim,0,2e-14);
        if(trace)fprintf(stderr,"model %.6g %.6g %.6g %.6g %.14g\n",c0,c1,off.norm(),(q.x-x).norm(),q.f);
        result=min(result,q);
    }
    for(int j=0;j<m;j++) if((j<l || j>=r) && j!=radial)
        result=scan(result,e.q[j],1.5,3);
    result=flatten(result,high,m);
    return result;
}
