"""Supplement only. Change the two formulas in the organizer's issue #3.

Both executables use the unchanged optimizer objects and a separate judge.
The seed column says 'official' because we use those seeds on the same
transform files. The evaluation is not official and is kept in its own folder.
"""
from pathlib import Path
import argparse, csv, os, subprocess as sp, sys
sys.path.insert(0,'scripts')
from run import seeds

out=Path('results/v7/issue3')
extra=Path('build/issue3')
def launch(jobs):
    sp.run(['git','diff','--exit-code','hl-v7-freeze','--','src','Makefile','scripts/prepare.py','scripts/run.py'],check=True)
    extra.mkdir(parents=True,exist_ok=True)
    out.mkdir(exist_ok=False)
    expr=Path('build/cec.inc').read_text()
    def replace_once(s,a,b):
        assert s.count(a)==1
        return s.replace(a,b)
    expr=replace_once(expr,'1.0 + (z[i] - 0.0)/4.0','1.0 + (z[i] - 1.0)/4.0')
    start=expr.index('void cf01 (double *x')
    end=expr.index('void cf02 (double *x')
    expr=expr[:start]+replace_once(expr[start:end],'/1e+30;','/1e+10;')+expr[end:]
    (extra/'cec.inc').write_text(expr)
    (extra/'judge.cpp').write_bytes(Path('src/judge.cpp').read_bytes())
    compile=['/usr/bin/g++','-std=c++20','-O3','-march=native','-fno-math-errno','-ffp-contract=off','-DNDEBUG','-Ibuild','-Isrc']
    obj=str(extra/'judge.o')
    sp.run(compile+['-Wno-unused-result','-c',str(extra/'judge.cpp'),'-o',obj],check=True)
    sp.run(compile+[obj,'src/hl.cpp','-o','build/hl3'],check=True)
    sp.run(['/usr/bin/g++',obj,'build/ide.o','build/optimizer.o','build/utils.o','-o','build/ide3'],check=True)
    env={k:v for k,v in os.environ.items() if k not in ('HL_TRACE','AUDIT_BENCH')}
    for name in ['hl3','ide3']:
        sp.run([sys.executable,'scripts/run.py',name,'official',str(out/(name+'.csv')),'-f','5','9','-j',str(jobs)],check=True,env=env)

def read(name):
    data={}
    with (out/(name+'.csv')).open() as file:
        for row in csv.DictReader(file):
            k=tuple(int(row[v]) for v in ('d','f','run'))
            d,f,r=k
            assert f in (5,9) and d in (10,20) and r in range(1,31) and k not in data
            assert (int(row['seed']),int(row['instance']))==seeds(d,f,r,'official','')
            e=float(row['error'])
            fe=int(row['fe'])
            assert 0<=e<float('inf') and 1<=fe<=int(row['budget'])=={10:200000,20:1000000}[d]
            assert e<1e-8 or fe==int(row['budget'])
            data[k]=(e if e>=1e-8 else 0,fe)
    assert len(data)==120
    return data
def report():
    a,b=read('hl3'),read('ide3')
    summary=[]
    for d in (10,20):
        for f in (5,9):
            u,v=([T[d,f,r] for r in range(1,31)] for T in (a,b))
            w=sum(x<y for x in u for y in v)
            t=sum(x==y for x in u for y in v)
            summary.append((d,f,w,t,900-w-t,(w+.5*t)/900,sum(x[0]==0 for x in u),sum(x[0]==0 for x in v)))
    with (out/'summary.csv').open('w',newline='') as file:
        writer=csv.writer(file,lineterminator='\n')
        writer.writerow('d f wins ties losses score_rate hl_hits ide_hits'.split())
        writer.writerows(summary)
    print(*summary,sep='\n')
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run',action='store_true')
    parser.add_argument('-j',type=int,default=4)
    a=parser.parse_args()
    if a.run:launch(a.j)
    report()
