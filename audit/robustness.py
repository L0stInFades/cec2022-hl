"""Secondary diagnostics. Keep each of the 24 strata and resample paired cases."""
import csv, random, sys, statistics
if '--v8' not in sys.argv:sys.argv.append('--v7')
import score as s

def rounded(row):
    err,fe=row
    return float(format(err,'.5g')),round(fe,-1)

def main():
    a,b=[s.entries(s.load(name,'holdout')) for name in ['hl','ide']]
    cases=[]
    groups=[]
    for d,f in s.tasks:
        g=[]
        for i,(x,y) in enumerate(zip(a[d,f],b[d,f]),1):
            value=(1 if x<y else 0 if x>y else .5)
            delta=int(x[0]==0)-int(y[0]==0)
            g.append((value,delta))
            u,v=rounded(x),rounded(y)
            cases.append((d,f,i,*x,*y,value,delta,1 if u<v else 0 if u>v else .5))
        groups.append(g)
    s.writer('paired.csv','d f run hl_threshold_error hl_fe ide_threshold_error ide_fe hl_score hit_gap rounded_score',cases)
    print('Paired score and rounded sensitivity',statistics.mean(r[-3] for r in cases),statistics.mean(r[-1] for r in cases))
    print('Paired threshold counts',s.Counter((r[3]==0,r[5]==0) for r in cases))
    rng=random.Random(7973)
    scores=[]
    gaps=[]
    for _ in range(10000):
        w=h=0
        for g in groups:
            for v,hits in rng.choices(g,k=30):
                w+=v
                h+=hits
        scores.append(w/720)
        gaps.append(h/720)
    rows=[]
    for name,observed,boot in [('paired_score',statistics.mean(r[-3] for r in cases),scores),
                               ('hit_gap',statistics.mean(r[-2] for r in cases),gaps)]:
        lo,*_,hi=statistics.quantiles(boot,n=40,method='inclusive')
        rows.append((name,observed,lo,hi))
    s.writer('bootstrap.csv','metric observed ci025 ci975',rows)
    print(*rows,sep='\n')
    for d,f in s.tasks:
        w,t,l=s.compare(a[d,f],b[d,f],True)
        print(d,f,w,t,l,sum(x[0]==0 for x in a[d,f]),sum(x[0]==0 for x in b[d,f]))
if __name__=='__main__':main()
