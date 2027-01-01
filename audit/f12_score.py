"""Validate, summarize and compare the pre-registered F12 experiments."""
import csv
import math
from pathlib import Path
import statistics as st
import sys

sys.argv.append('--v8')
import score
from f12_run import root, key, variants, solvers, seeds

DIMS=(10,20)
BUDGET={10:200000,20:1000000}
EPS=1e-8

def read(path):
    with path.open() as stream:
        yield from csv.DictReader(stream)

def signatures(path):
    return {Path(fname).name:h for h,fname in (line.split() for line in path.read_text().splitlines())}

def load(path,solver,sha,track='holdout',n=30,secret=key,whole_suite=False,dims=DIMS):
    cases={}
    for row in read(path):
        if whole_suite and row['f']!='12':continue
        d,f,i,seed,inst,cap,fe,first=(int(row[k]) for k in 'd f run seed instance budget fe firstbest'.split())
        assert (row['solver'],row['binary'],row['track'])==(solver,sha,track),path
        assert d in dims and f==12 and 1<=i<=n and (d,i) not in cases
        assert (seed,inst)==seeds(d,12,i,track,secret)
        assert 1<=first<=fe<=cap==BUDGET[d]
        err=float(row['error'])
        assert math.isfinite(err) and err>=0 and (fe==cap or err<EPS)
        assert err>=EPS or first==fe
        checkpoints=[float(row[f'e{k}']) for k in range(16)]
        assert all(map(math.isfinite,checkpoints))
        assert checkpoints==sorted(checkpoints,reverse=True) and checkpoints[-1]==max(err,EPS)
        cases[d,i]=(err,fe,inst,seed)
    assert len(cases)==len(dims)*n,path
    return cases

def interval(h,n):
    # Wilson score interval per dimension. The fixed landscape has repeated seeds only.
    z=st.NormalDist().inv_cdf(.975)
    mid=h+z*z/2
    half=z*math.sqrt(h*(1-h/n)+z*z/4)
    return (mid-half)/(n+z*z),min(1,(mid+half)/(n+z*z))

def stats(track,name,cases,d):
    group=[v for (dim,_),v in sorted(cases.items()) if d==dim]
    errors=[v[0] for v in group]
    success=sorted(v[1] for v in group if v[0]<EPS)
    n,h=len(group),len(success)
    ci=interval(h,n) if track!='official' else ('','')
    quantiles=[st.median(success),success[math.ceil(.90*h)-1],success[math.ceil(.95*h)-1],
               max(success)] if h else ['']*4
    return (track,name,d,n,h,h/n,*ci,*quantiles,min(errors),st.median(errors),
            max(errors),sum(v[1] for v in group))

def paired(track,aa,bb,a,b,d):
    def value(case):
        e,fe=case[:2]
        return (0 if e<EPS else e,fe)
    assert a.keys()==b.keys() and all(a[k][2:]==b[k][2:] for k in a)
    keys=sorted(k for k in a if k[0]==d)
    w,t,l=score.compare([value(a[k]) for k in keys],[value(b[k]) for k in keys],paired=True)
    return track,aa,bb,d,w,t,l,(w+.5*t)/len(keys)

def fresh(extra):
    primary={int(r['instance']) for r in read(root/'hl_holdout.csv')}
    more={v[2] for v in extra.values()}
    assert len(more)==1000 and len(primary)==720 and more.isdisjoint(primary)
    assert 0 not in more|primary
    prev=[*Path('results').glob('v*.csv'),*Path('results/f12').glob('*.csv'),
          *Path('results/v7').glob('hl_*.csv'),Path('results/hl_holdout.csv')]
    dev={int(r['instance']) for f in prev for r in read(f) if r.get('instance','0')!='0'}
    assert dev.isdisjoint(primary|more)
    print('Validated unique instances',len(primary),len(more),'overlap with',len(dev),'earlier instances',0)

def historical():
    hist,_=score.archive()
    results=[]
    for team,group in sorted(hist.items()):
        for d in DIMS:
            errs=[v[0] for v in group[d,12]]
            assert len(errs)==30 and all(math.isfinite(x) and x>=0 for x in errs)
            results.append((team,d,len(errs),sum(x<EPS for x in errs),min(errs),st.median(errs),max(errs)))
    score.writer('f12_archive.csv','team d n hits min_error median_error max_error',results)
    print('Historical archive',sum(r[3] for r in results),'hits in',sum(r[2] for r in results),'runs')
    for d in DIMS:print('Historical best',min((r for r in results if r[1]==d),key=lambda r:r[4]))

def main():
    old=signatures(Path('results/v7/binaries.sha256'))
    controls=signatures(root/'controls.sha256')
    assert set(controls)==set(solvers)
    assert old['hl']==controls['v7base'] and old['ide']==score.signatures['ide']
    assert (root/'ide_official.csv').read_bytes()==Path('results/v7/ide_official.csv').read_bytes()
    data={}
    for track in ('official','holdout'):
        for name,solver in [('v8','hl'),('ide','ide')]:
            data[track,name]=load(root/f'{solver}_{track}.csv',solver,score.signatures[solver],
                                  track,whole_suite=True)
    data['official','v7']=load(Path('results/v7/hl_official.csv'),'hl',old['hl'],'official',whole_suite=True)
    extra=load(root/'hl_extra.csv','hl',score.signatures['hl'],n=500,secret=key+'/extra')
    data['extra','v8']=extra
    fresh(extra)
    historical()
    for name in solvers:
        runs=load(root/'controls'/f'{name}.csv',name,controls[name])
        if name.removesuffix('_v7') in variants:
            data[name.removesuffix('_v7'),'v7' if name.endswith('_v7') else 'v8']=runs
        else:
            data['holdout','v7' if name=='v7base' else name]=runs
    output=[]
    comparisons=[]
    for track in ('official','holdout','extra',*variants):
        for (arm,name),cases in data.items():
            if arm!=track: continue
            rows=[stats(track,name,cases,d) for d in DIMS]
            print(arm,name,'hits',sum(r[4] for r in rows),'/',sum(r[3] for r in rows),
                  'median hit FE',*(r[8] or '-' for r in rows))
            output.extend(rows)
            if name!='v8' and track!='official':
                for d in DIMS:
                    comparisons.append(paired(track,'v8',name,data[track,'v8'],cases,d))
    fields=('arm method d n hits rate wilson025 wilson975 median_hit_fe p90_hit_fe p95_hit_fe max_hit_fe '
            'min_error median_error max_error total_fe')
    score.writer('f12_summary.csv',fields,output)
    score.writer('f12_comparisons.csv','arm method opponent d wins ties losses score_rate',comparisons)
    for (d,i),(err,fe,inst,seed) in sorted(extra.items()):
        if err>=EPS:print('Extra miss',d,i,err,fe,inst,seed)

if __name__=='__main__':
    main()
