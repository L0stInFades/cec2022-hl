"""Test the frozen harness against upstream and audit all geometry in isolation."""
from pathlib import Path
import random, subprocess as sp, os, sys
sys.path.insert(0,'scripts')
from run import seeds,cwd
def run(command,**kw):return sp.check_output(command,text=True,**kw)
version='v8' if '--v8' in sys.argv else ('v7' if '--v7' in sys.argv else 'v6')
root=Path('results')/(version if version!='v6' else '')
assert not run(['git','diff',f'hl-{version}-freeze','--','src','Makefile','scripts/run.py','scripts/prepare.py'])
flags=['/usr/bin/g++','-std=c++20','-O2','-march=native','-ffp-contract=off','-fno-math-errno','-Isrc','-Ibuild','-Wno-unused-result','-Wno-return-type']
Path('build/WINDOWS.H').write_text('')
sp.run(flags+['audit/reference.cpp',str(cwd/'cec22_test_func.cpp'),'-o','build/reference'],check=True)
sp.run(flags+['audit/geometry.cpp','-o','build/geometry'],check=True)
def binary(name):return str(Path('build',name).resolve())
key=(root/'holdout.key').read_text().strip()
samples=[]
count=0
rng=random.Random(664)
for d in (10,20):
    for f in range(1,13):
        for r in range(1,31):
            samples.append('%d %d %d\n'%(d,f,seeds(d,f,r,'holdout',key)[1]))
        points=[[rng.uniform(-100,100) for _ in range(d)] for _ in range(100)]
        points.extend([[v]*d for v in (-100,0,100)])
        inp=''.join(' '.join(map(str,x))+'\n' for x in points)
        ref=run([binary('reference'),str(d),str(f)],input=inp,cwd=cwd)
        obs=run([binary('hl'),str(d),str(f),'123','0','200000'],input=inp,cwd=cwd,env=dict(os.environ,AUDIT_BENCH='1'))
        a=list(map(float,ref.split()))
        b=list(map(float,obs.split()))
        assert len(a)==103 and abs(b[0])<1e-8 and a==b[3:], (d,f)
        count+=len(a)
if version in ('v7','v8'):
    old=Path('results/holdout.key').read_text().strip()
    assert old!=key and len(bytes.fromhex(key))==16
    fresh={int(row.split()[-1]) for row in samples}
    previous={seeds(d,f,r,'holdout',old)[1] for d in (10,20) for f in range(1,13) for r in range(1,31)}
    assert len(fresh)==720 and fresh.isdisjoint(previous)
    print('fresh_distinct_instances',len(fresh),'overlap_with_v6',len(fresh & previous))
    if version=='v8':
        oldkey=Path('results/v7/holdout.key').read_text().strip()
        prev={seeds(d,f,r,'holdout',oldkey)[1] for d in (10,20) for f in range(1,13) for r in range(1,31)}
        assert oldkey!=key and fresh.isdisjoint(prev)
        print('overlap_with_v7',len(fresh & prev))
    assert all(not Path('src',name).exists() for name in ['mixture.hpp','ridge.hpp'])
    symbols=run(['nm','-C',binary('hl')])
    assert all(name not in symbols for name in ['hl::mixture(', 'hl::ridge(', 'hl::Radial::','hl::probeCenters('])
    print('removed_model_symbols',0)
details=run([binary('geometry')],cwd=cwd,input=''.join(samples))
print(f'official_exact_matches {count}\nofficial_anchors 24')
print(details,end='')
