"""Replay one run per task by default, or all 2,880 runs with --all."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse, csv, hashlib, os, subprocess, sys

sys.path.insert(0,'scripts')
from run import seeds
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--directory',type=Path,default=Path('.'),help='clean build root for the matching solver freeze')
parser.add_argument('--all',action='store_true')
parser.add_argument('-j',type=int,default=4)
parser.add_argument('--track',choices=['official','holdout'])
parser.add_argument('--v8',action='store_true')
args=parser.parse_args()
root=args.directory.resolve()
data=Path('results/v8' if args.v8 else 'results/v7')
k=(data/'holdout.key').read_text().strip()
env={a:b for a,b in os.environ.items() if a not in ('HL_TRACE','AUDIT_BENCH')}
def replay(item):
    exe,row=item
    d,f,r=[int(row[v]) for v in ('d','f','run')]
    seed,instance=seeds(d,f,r,row['track'],k)
    budget={10:200000,20:1000000}[d]
    assert tuple(int(row[v]) for v in ('seed','instance','budget'))==(seed,instance,budget)
    cmd=[exe,*map(str,(d,f,seed,instance,budget))]
    got=subprocess.check_output(cmd,text=True,cwd=root/'vendor/CEC2022/C-Code',env=env,timeout=300).strip()
    expected=','.join([row['fe'],row['error'],row['firstbest']]+[row['e'+str(i)] for i in range(16)])
    if got!=expected:raise ValueError((cmd,r,got,expected))
    return d,f,r
for track in ([args.track] if args.track else ['holdout','official']):
    for solver in ('hl','ide'):
        exe=root/'build'/solver
        signature=hashlib.sha256(exe.read_bytes()).hexdigest()
        with (data/f'{solver}_{track}.csv').open() as f:
            rows=[r for r in csv.DictReader(f) if args.all or r['run']=='1']
        assert all(r['binary']==signature and r['track']==track and r['solver']==solver for r in rows)
        with ThreadPoolExecutor(args.j) as pool:
            results=set(pool.map(replay,[(exe,r) for r in rows]))
        assert len(results)==len(rows)==(720 if args.all else 24)
        print(track,solver,len(rows),'exact replays',flush=True)
