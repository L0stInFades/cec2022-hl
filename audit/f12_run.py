"""Verify anchors first, then run all non-primary F12 arms on paired instances.
The raw directory is exclusive. Reruns cannot overwrite the archived records.
"""
import argparse, hashlib, os, subprocess as sp, sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,'scripts')
from run import seeds,cwd
variants=('radii','laplace','ellipsoid','decoy')
solvers=('v7base','random_plane','no_balance')+tuple(k for v in variants for k in (v,v+'_v7'))
root=Path('results/v8')
key=(root/'holdout.key').read_text().strip()
env={k:v for k,v in os.environ.items() if k not in ('HL_TRACE','AUDIT_BENCH')}

def check_anchors(pair):
    d,r=pair
    seed,inst=seeds(d,12,r,'holdout',key)
    for v in variants:
        args=[str(Path('build',v).resolve()),str(d),'12',str(seed),str(inst),'200000']
        obs=sp.check_output(args,text=True,input='',env=dict(env,AUDIT_BENCH='1'),cwd=cwd)
        err,orth,small=map(float,obs.split())
        if abs(err)>=1e-8 or orth>=1e-12 or small<=0:raise ValueError((args,obs))
    return len(variants)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('-j',type=int,default=6)
    parser.add_argument('--out',type=Path,default=root/'controls')
    args=parser.parse_args()
    sp.run(['git','diff','--exit-code','hl-v8-freeze','--','src','Makefile','scripts'],check=True)
    sp.run(['sha256sum','-c',root/'controls.sha256'],check=True)
    assert len({hashlib.sha256(Path('build',name).read_bytes()).digest() for name in solvers})==len(solvers)
    args.out.mkdir(exist_ok=False)
    with ThreadPoolExecutor(args.j) as pool:
        checked=sum(pool.map(check_anchors,[(d,r) for d in (10,20) for r in range(1,31)]))
    print('Transfer anchors checked',checked,flush=True)
    for name in solvers:
        sp.run([sys.executable,'scripts/run.py',name,'holdout',str(args.out/(name+'.csv')),
                '-k',key,'-j',str(args.j),'-f','12'],env=env,check=True)
if __name__=='__main__':main()
