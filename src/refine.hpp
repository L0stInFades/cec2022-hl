// Projected inverse BFGS refinement. If a step lands on a face, remove its
// outward component and allow descent to continue in the tangent space.
Point refine(Point p,int iters){
    double h=2e-5;
    V g=gradient(p,h);
    Mat inv=Mat::I();
    for(int k=0;k<iters;k++){
        V inward=-1*g;
        for(int j=0;j<n;j++){
            if(abs(p.x[j])>=100-1e-11 && inward[j]*p.x[j]>0) inward[j]=0;
        }
        V d=inv.apply(inward);
        for(int j=0;j<n;j++)
            if(abs(p.x[j])>=100-1e-11 && d[j]*p.x[j]>0) d[j]=0;
        if(dot(g,d)>=0) d=inward;
        if(d.norm()<1e-12) break;
        Point q;
        for(double a=1;a>1e-10;a*=.3){
            q=query(p.x+a*d);
            if(q<p && q.f<p.f+1e-4*dot(g,q.x-p.x)) break;
        }
        if(!(q<p)) break;
        V s=q.x-p.x,gg=gradient(q,h),y=gg-g;
        for(int j=0;j<n;j++) if(inward[j]==0 && abs(p.x[j])>=100-1e-11) y[j]=0;
        double den=dot(y,s);
        if(den>1e-10*s.norm()*y.norm()){
            V z=inv.apply(y);
            inv.rank1(s,s,(1+dot(y,z)/den)/den);
            inv.rank1(s,z,-1/den);
            inv.rank1(z,s,-1/den);
        }
        p=q;g=gg;
    }
    return p;
}
// Positive definite quadratic model on the free face, followed by an
// all-direction expansion and contraction for conical neighborhoods.
Point precise(Point p){
    for(int it=0;it<3;it++){
        V g=gradient(p,1e-4);
        Mat H=hessian(p,.01);
        V base=p.x;
        for(int j=0;j<n;j++) if(abs(p.x[j])>99.999 && g[j]*p.x[j]<0){
            base[j]=copysign(100.,p.x[j]);
            for(int i=0;i<n;i++) H[i][j]=H[j][i]=0;
            H[j][j]=1;g[j]=0;
        }
        Eig e(H);
        V z=e.q.apply(g);
        for(int j=0;j<n;j++) z[j]/=max(e.val[j],1e-7);
        V d=e.q.lift(z);
        if(d.norm()>10) break;
        Point q=query(base-d);
        if(q.f>=p.f) break;
        p=q;
    }
    p=best;
    Frame full;for(int j=0;j<n;j++) full.push_back(axis(j));
    for(double scale:{1e-5,1e-8,1e-11})
        p=simplex(p,full,scale,3e-15);
    for(int i=0;i<40;i++){
        Point q=p;
        double r=pow(10.,-11-i%5);
        for(int j=0;j<n;j++) for(int sign:{-1,1}){
            V x=q.x;
            x[j]=i<25?x[j]+sign*r:nextafter(x[j],sign*INFINITY);
            q=min(q,query(x));
        }
        p=q;
    }
    return p;
}
