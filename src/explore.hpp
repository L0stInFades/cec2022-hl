// Try a set of parallel, long, finely sampled chords. If several valleys
// have similar depth, try the corresponding combination before descent.
Point chordSearch(Point p,const Mat& B,double spacing){
    Point orig=p;
    V all;
    for(int j=0;j<n;j++){
        Point q=scan(orig,B[j],spacing,5);
        all+=q.x-orig.x;
        p=min(p,q);
    }
    return min(p,query(orig.x+all));
}

void explore(Point center,const vector<Point>& init,int budget){
    Mat coord=Mat::I();
    int prev=calls;
    // Test nonlocal moves on a fresh start even if a previous local optimum
    // is better. This avoids collapsing all restarts into its basin.
    for(int j=0;j<2;j++){
        Point x=j?query(uniform()*.7):center;
        Point z=chordSearch(x,coord,.7);
        if(z.f<x.f){
            z=sweep(z,coord,.65,4);
            polish(z,3*n);
        }
    }
    logstage("jump");
    int cycle=0;
    while(calls<budget){
        Point a=cycle%3==0?best:(cycle%3==1?init[cycle%init.size()]:query(uniform()*.82));
        double span=cycle%3==0?22:30;
        int length=(cycle==0 || cycle%4==3)?540:145;
        Point p=isotropic(a,span,length);
        logstage("rank");
        p=polish(p,10*n);
        logstage("polish");
        if(cycle%3==0){
            Point z=query(uniform()*.65);
            Eig e(accurate(z,.02));
            for(int k=0;k<3;k++){
                z=sweep(z,e.q,k?.65:1.4,4);
                e=Eig(accurate(query(box(z.x+gauss()*5,95)),.025));
            }
            polish(z,6*n);
        }
        else if(cycle%3==1){
            Point z=query(uniform()*.85);
            for(int k=0;k<2;k++) z=sweep(z,coord,.4,5);
            polish(z,4*n);
        } else {
            for(int j=0;j<6;j++) polish(query(uniform()*.9),5*n);
        }
        logstage("rescan");
        if(calls-prev>budget/6){
            refine(best,5*n); precise(best); prev=calls;
        }
        cycle++;
    }

}
