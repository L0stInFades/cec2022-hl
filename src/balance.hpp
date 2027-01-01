// Equilibrate a cross-polytope around a sharp minimum. Choose its frame
// by a Householder map so that every spoke has the same projection on
// the steep direction. Common-mode asymmetry is removed by centering.
// Estimate the local slope from two radii, cancelling a square-root term.
Point balance(Point p){
    V normal=unit(gauss());
    for(int rep=0;rep<3;rep++){
        p=brent(p,normal,-1,1,0,3e-16);
        V g=gradient(query(p.x+1e-6*normal),2e-8)-gradient(query(p.x-1e-6*normal),2e-8);
        if(g.norm()<.01)return p;
        normal=unit(g);
    }
    Point top=p;
    V ones;
    for(int j=0;j<n;j++)ones[j]=1/sqrt(n);
    double h=2;
    for(int step=0;step<55 && h>2e-12;step++){
        if(h>1e-7){
            double r=min(2e-7,h*.01);
            V g=gradient(query(p.x+r*normal),r*.009)-gradient(query(p.x-r*normal),r*.009);
            if(g.norm()>1e-6)normal=unit(g);
        }
        V v=unit(normal+copysign(1.,dot(normal,ones))*ones);
        double linear=0;
        V odd;
        for(int j=0;j<n;j++){
            V u=axis(j)-2*v[j]*v;
            double a=query(p.x+h*u).f,b=query(p.x-h*u).f;
            double c=query(p.x+4*h*u).f,d=query(p.x-4*h*u).f;
            linear+=.25*(c+d-2*(a+b)+2*p.f);
            odd+=u*((b-a)*.5);
        }
        odd-=dot(odd,normal)*normal;
        V move=(h*n/max(1e-15,linear))*odd;
        if(move.norm()>1.8*h)move=unit(move)*1.8*h;
        p=brent(query(p.x+move),normal,-2*h,2*h,0,2e-16);
        top=min(p,top);
        if(trace)fprintf(stderr,"balance %.3g %.4g %.4g %.15g %.15g\n",h,linear/n/h,move.norm(),p.f,top.f);
        h*=move.norm()>.5*h ? .98 : move.norm()>.15*h ? .60 : .36;
    }
    return top;
}
