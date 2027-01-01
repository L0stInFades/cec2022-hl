"""Check the separately drawn F12 follow-up and compare its two frozen solvers."""
import csv
from pathlib import Path
from f12_score import DIMS, EPS, load, paired, read, signatures, stats

data=Path('results/resurvey')
secret=(data/'holdout.key').read_text().strip()
hashes=signatures(data/'binaries.sha256')
assert len(bytes.fromhex(secret))==16
assert hashes['hl']==signatures(Path('results/v8/binaries.sha256'))['hl']
assert hashes['hl']!=hashes['resurvey']
assert all(p.read_text().strip()!=secret for p in Path('results').rglob('holdout.key') if p.parent!=data)
cases={k:load(data/(k+'.csv'),k,h,n=1000,secret=secret) for k,h in hashes.items()}
# The later experiment deliberately replays three misses in old_regression.csv.
# Its actual fresh IDs must still be disjoint from this experiment.
old={int(r['instance']) for path in Path('results').rglob('*.csv') if data not in path.parents
     and path!=Path('results/offset/old_regression.csv')
     for r in read(path) if r.get('instance','0')!='0'}
new={r[2] for r in cases['hl'].values()}
assert len(new)==2000 and 0 not in new and not new&old
print('Unique landscapes',len(new),'overlap with earlier instances',len(new&old))
before=cases['hl']
after=cases['resurvey']
with (data/'summary.csv').open('w',newline='') as out:
    w=csv.writer(out,lineterminator='\n')
    w.writerow('method d n hits rate wilson025 wilson975 median_hit_fe p90_hit_fe p95_hit_fe max_hit_fe min_error median_error max_error total_fe'.split())
    for name,c in cases.items():
        for d in DIMS:
            row=stats('holdout',name,c,d)
            w.writerow(row[1:])
            print(name,d,row[4],'/',row[3],'median hit FE',row[8],'total FE',row[-1])
with (data/'comparison.csv').open('w',newline='') as out:
    w=csv.writer(out,lineterminator='\n')
    w.writerow('method opponent d wins ties losses score_rate new_only old_only both neither'.split())
    for d in DIMS:
        result=paired('holdout','resurvey','hl',after,before,d)
        counts=[0]*4
        for k,a in after.items():
            if k[0]!=d:continue
            b=before[k]
            counts[int(a[0]<EPS)+2*int(b[0]<EPS)]+=1
            if a[0]>=EPS or b[0]>=EPS: print('At least one miss',k,'v8',b[:2],'resurvey',a[:2])
        row=(*result[1:],counts[1],counts[2],counts[3],counts[0])
        w.writerow(row)
        print('Paired',row)
with (data/'paired.csv').open('w',newline='') as out:
    w=csv.writer(out,lineterminator='\n')
    w.writerow('d run instance seed hl_error hl_fe resurvey_error resurvey_fe'.split())
    for k in sorted(after):
        w.writerow((*k,*after[k][2:],*before[k][:2],*after[k][:2]))
# The failed v8 case and its other optimizer seeds are kept completely separate.
p=list(read(Path('results/v8/retry59.csv')))
q=list(read(data/'retry59.csv'))
assert len(p)==len(q)==100 and len({r['seed'] for r in q})==100
for a,b in zip(p,q):
    assert a['binary']==hashes['hl'] and b['binary']==hashes['resurvey']
    assert all(a[k]==b[k] for k in ('retry','seed','instance'))
    assert int(a['instance']) not in new
print('Diagnostic case 59 only, baseline and follow-up hits',*[sum(float(r['error'])<EPS for r in arm) for arm in (p,q)])
