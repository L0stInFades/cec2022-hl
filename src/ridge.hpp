// A conical basin may contain a much steeper crease. First bracket the
// crease. Estimate its normal, then average paired offsets on either side.
// Tangential differences remove most of the common singular term.
Point ridge(Point p){
    V normal=unit(gauss());
    for(double h=.002;h>1e-11;h*=.6){
        Point t=brent(p,normal,-6*h,6*h,0,3e-16);
        p=min(p,t);
        V probe=p.x+normal*min(1e-9,.08*h);
        V g=gradient(query(probe),max(1e-13,min(2e-11,.005*h)));
        if(g.norm()<1e-5)break;
        if(h>1e-8)normal=unit(g);
        Mat tangent;
        int m=0;
        int dominant=0;
        for(int j=1;j<n;j++)if(abs(normal[j])>abs(normal[dominant]))dominant=j;
        V reflect=unit(normal+axis(dominant)*copysign(1.,normal[dominant]));
        for(int i=0;i<n;i++)if(i!=dominant)tangent[m++]=axis(i)-reflect*(2*reflect[i]);
        auto pair=[&](V x){
            return (query(x+h*normal).f+query(x-h*normal).f)*.5;
        };
        double mid=pair(p.x);
        V slope;
        double change=0;
        for(int i=0;i<m;i++){
            V v=tangent[i]*h;
            double hi=pair(p.x+v),lo=pair(p.x-v);
            slope+=tangent[i]*(hi-lo);
            change+=.5*(hi+lo)-mid;
        }
        V delta=slope*(-.2928932188134525*h*m/max(1e-14,change));
        if(delta.norm()>1.5*h)delta=unit(delta)*1.5*h;
        Point moved=query(p.x+delta);
        t=brent(moved,normal,-3*h,3*h,0,2e-16);
        p=t;
        if(trace)fprintf(stderr,"ridge %.2g %.8g %.14g %.14g\n",h,delta.norm(),p.f,best.f);
    }
    p=best;
    for(int k=0;k<100;k++){
        V u=unit(gauss());
        Point q=brent(p,u,-1e-10,1e-10,0,1e-16);
        if(q<p)p=q;
    }
    return p;
}
