"""Validate the last disjoint paired F12 test. Primary inference is 10D only."""
from pathlib import Path
from fractions import Fraction
import csv, math
from f12_score import EPS, load, read, paired, stats, signatures

data=Path('results/offset')
key=(data/'holdout.key').read_text().strip()
hashes=signatures(data/'binaries.sha256')
assert hashes['hl']==signatures(Path('results/v8/binaries.sha256'))['hl']
assert hashes['hl']!=hashes['offset']
assert len(bytes.fromhex(key))==16
previous={int(r['instance']) for f in Path('results').rglob('*.csv')
          if data not in f.parents for r in read(f) if r.get('instance','0')!='0'}
evaluated=set()

def save(file,fields,rows):
    with (data/file).open('w',newline='') as out:
        w=csv.writer(out,lineterminator='\n')
        w.writerow(fields.split())
        w.writerows(rows)

summary=[]
comparisons=[]
cases=[]
for d,n in ((10,5000),(20,1000)):
    def arm(name):
        raw=load(data/f'{name}_{d}.csv',name,hashes[name],n=n,secret=key,dims=(d,))
        row=stats('holdout',name,raw,d)
        summary.append(row[1:])
        print(name,d,row[4],'/',n,'Wilson 95%',row[6:8],'median hit FE',row[8],'total FE',row[-1])
        return raw
    a,b=arm('offset'),arm('hl')
    result=paired('holdout','offset','hl',a,b,d)
    counts=[0]*4
    for k in sorted(a):
        x,y=a[k],b[k]
        assert x[2]!=0 and x[2] not in previous and x[2] not in evaluated
        evaluated.add(x[2])
        counts[int(x[0]<EPS)+2*int(y[0]<EPS)]+=1
        cases.append((*k,*x[2:],*y[:2],*x[:2]))
        if max(x[0],y[0])>=EPS:print('At least one miss',k,'v8',y[:2],'offset',x[:2])
    wins,losses=counts[1:3]
    m=wins+losses
    p=min(1,Fraction(2*sum(math.comb(m,i) for i in range(min(wins,losses)+1)),2**m))
    row=(*result[1:],wins,losses,counts[3],counts[0],(wins-losses)/n,float(p))
    comparisons.append(row)
    print('Paired',result[1:],'new-only, v8-only, both, neither',row[7:11],
          'rate delta',row[-2],'two-sided exact McNemar p',row[-1])
assert len(evaluated)==6000
print('Distinct instances',len(evaluated),'overlap with earlier instances',len(evaluated&previous))
save('summary.csv','method d n hits rate wilson025 wilson975 median_hit_fe p90_hit_fe p95_hit_fe max_hit_fe min_error median_error max_error total_fe',summary)
save('comparison.csv','method opponent d wins ties losses score_rate new_only old_only both neither rate_delta exact_mcnemar_p',comparisons)
save('paired.csv','d run instance seed hl_error hl_fe offset_error offset_fe',cases)
# Diagnostics are never pooled with either confirmatory arm.
old_failures={}
for source in ('v8/hl_extra','resurvey/hl'):
    for r in read(Path('results')/(source+'.csv')):
        if float(r['error'])>=EPS:
            old_failures[int(r['instance'])]=(source,r['d'],r['run'],r['seed'])
rechecked={}
for r in read(data/'old_regression.csv'):
    inst=int(r['instance'])
    assert inst not in rechecked and inst not in evaluated
    assert int(r['fe'])<=200000 and 0<=float(r['error'])<EPS
    rechecked[inst]=tuple(r[k] for k in ('source','d','run','seed'))
assert len(rechecked)==4 and rechecked==old_failures
print('Diagnostic only, all four past failures rechecked, zero in fresh sample')
fixed=load(data/'fixed_regression.csv','offset',hashes['offset'],track='official')
original=load(Path('results/v8/hl_official.csv'),'hl',hashes['hl'],track='official',whole_suite=True)
print('Official regression only',sum(v[0]<EPS for v in fixed.values()),'hits of',len(fixed),
      'identical error and FE to v8',sum(v==original[k] for k,v in fixed.items()))
