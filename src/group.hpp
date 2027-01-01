using Frame=vector<V>;
V sample(const Frame& a,double sigma){
    V v;
    for(V u:a) v+=u*(sigma*normal(rng));
    return v;
}
Point inside(Point p,V v){
    double z=min(1.,.999999*ray(p.x,v));
    return query(p.x+v*z);
}
// Local search in a linear subspace. Keep every trial in its affine slice.
Point simplex(Point base,const Frame& a,double step,double tol=1e-10){
    int m=a.size();
    vector<Point> pop(m+1);pop[0]=base;
    for(int i=0;i<m;i++){
        V v=a[i]*step;
        if(ray(base.x,v)<1) v*=-1;
        pop[i+1]=inside(base,v);
    }
    for(int j=0;j<120*m+40;j++){
        sort(pop.begin(),pop.end());
        if((pop[m].x-pop[0].x).norm()<tol || (j>8 && pop[m].f==pop[0].f)) break;
        V center;
        for(int i=0;i<m;i++) center+=pop[i].x;
        center=center/m;
        V delta=center-pop[m].x;
        auto line=[&](double t){return inside(pop[0],center-pop[0].x+t*delta);};
        Point r=line(1);
        if(r<pop[0]) pop[m]=min(r,line(2));
        else if(r<pop[m-1]) pop[m]=r;
        else {
            Point z=line(r<pop[m]?.5:-.5);
            if(z<min(r,pop[m])) pop[m]=z;
            else for(int i=1;i<=m;i++) pop[i]=query((pop[i].x+pop[0].x)*.5);
        }
    }
    return *min_element(pop.begin(),pop.end());
}
Point differential(Point start,const Frame& a,int limit,double radius){
    int size=10+5*a.size();
    vector<Point> pop{start};
    for(int i=1;i<size;i++) pop.push_back(inside(start,sample(a,radius*unif())));
    int end=calls+limit,stale=0;
    Point top=*min_element(pop.begin(),pop.end());
    auto pick=[&](int k){return int(unif()*k);};
    while(calls<end && stale<80){
        double old=top.f;
        sort(pop.begin(),pop.end());
        for(int i=0;i<size;i++){
            int j=pick(size),k=pick(size),l=pick(max(2,size/5));
            double f=.35+.55*unif();
            V dir=(pop[j].x-pop[k].x+pop[l].x-pop[i].x)*f;
            if(unif()<.4){
                V part=a[pick(a.size())];
                dir=part*dot(part,dir);
            }
            Point r=inside(pop[i],dir);
            if(r<pop[i]) pop[i]=r;
            top=min(top,r);
        }
        stale=(old==top.f)?stale+1:0;
    }
    return top;
}
// Use offsets between nearby stationary points to learn possible periods.
// Test translated points on each inferred lattice direction.
Point periodic(Point p,const Frame& a,double radius=1){
    Point base=simplex(p,a,.15*radius);
    vector<V> shifts;
    for(int k=0;k<8*(int)a.size();k++){
        V v=unit(sample(a,1))*(radius*(.65+unif()*.22));
        Point q=simplex(inside(base,v),a,.15*radius,1e-7);
        V offset=q.x-base.x;
        if(offset.norm()<.15*radius || offset.norm()>1.7*radius) continue;
        offset=offset/offset.norm();
        bool duplicate=false;
        for(V d:shifts) if(abs(dot(d,offset))>.995) duplicate=true;
        if(!duplicate) shifts.push_back(offset);
        if(shifts.size()>=a.size()+2) break;
    }
    Point r=base;
    for(V d:shifts){
        double len=dot(d,d);
        (void)len;
        for(int sign:{-1,1}){
            double lim=min(200.,ray(r.x,d*sign));
            Point b=r;
            for(double t=radius;t<lim;t+=radius){
                Point z=query(r.x+d*(sign*t));
                if(z<b) b=z;
            }
            if(b<r) r=simplex(b,a,.1*radius);
        }
    }
    return r;
}
