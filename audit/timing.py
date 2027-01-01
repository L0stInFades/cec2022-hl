"""Single-thread CPU timings on F1, supplementary to the FE-based results."""
from pathlib import Path
import csv, os, statistics, subprocess as sp, sys
sys.path.insert(0,'scripts')
from run import cwd,seeds

sp.run(['git','diff','--exit-code','hl-v7-freeze','--','src'],check=True)
sp.run(['/usr/bin/g++','-std=c++20','-O3','-march=native','-fno-math-errno','-ffp-contract=off','-DNDEBUG','-Ibuild','-Isrc','-Wno-unused-result','audit/timing.cpp','src/hl.cpp','-o','build/timing'],check=True)
env={k:v for k,v in os.environ.items() if k not in ('HL_TRACE','AUDIT_BENCH')}
def elapsed(d,mode,r=1):
    seed=seeds(d,1,r,'official','')[0]
    result=sp.check_output([Path('build/timing').resolve(),str(d),str(mode),str(seed)],text=True,cwd=cwd,env=env)
    return float(result.split()[0])
with Path('results/v7/timing.csv').open('x',newline='') as out:
    w=csv.writer(out,lineterminator='\n')
    w.writerow('d t0_s t1_s t2_1_s t2_2_s t2_3_s t2_4_s t2_5_s t2_mean_s normalized'.split())
    t0=elapsed(10,0)
    for d in (10,20):
        t1=elapsed(d,1)
        t2=[elapsed(d,2,i) for i in range(1,6)]
        avg=statistics.mean(t2)
        w.writerow((d,t0,t1,*t2,avg,(avg-t1)/t0))
        print(d,t0,t1,t2,avg,(avg-t1)/t0)
