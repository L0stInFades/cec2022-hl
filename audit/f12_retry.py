"""Post-hoc diagnostic only. Repeat the missed landscape with other optimizer seeds.
Never substitute these runs into a primary or extra set.
"""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse, csv, hashlib, os, statistics, subprocess as sp

data=Path('results/v8')
with (data/'hl_extra.csv').open() as f:
    miss,=[row for row in csv.DictReader(f) if float(row['error'])>=1e-8]
instance=miss['instance']
signature=miss['binary']
exe=Path('build/hl').resolve()
env={k:v for k,v in os.environ.items() if k not in ('HL_TRACE','AUDIT_BENCH')}

def run(i):
    seed=int.from_bytes(hashlib.sha256(f'f12-retry/{instance}/{i}'.encode()).digest()[:4],'little')
    cmd=[exe,miss['d'],'12',str(seed),instance,miss['budget']]
    results=sp.check_output(cmd,cwd='vendor/CEC2022/C-Code',text=True,env=env,timeout=300).strip().split(',')
    assert len(results)==19 and int(results[0])<=int(miss['budget'])
    assert float(results[1])<1e-8 or results[0]==miss['budget']
    return [i,seed,instance,*results,signature]

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--solver',choices=['hl','resurvey'],default='hl')
    p.add_argument('-j',type=int,default=4)
    p.add_argument('--output',type=Path,default=data/'retry59.csv')
    args=p.parse_args()
    if args.solver=='resurvey':
        exe=Path('build/resurvey').resolve()
        signature=(Path('results/resurvey/binaries.sha256').read_text().splitlines()[1].split()[0])
    assert hashlib.sha256(exe.read_bytes()).hexdigest()==signature
    with args.output.open('x',newline='') as out,ThreadPoolExecutor(args.j) as pool:
        rows=list(pool.map(run,range(1,101)))
        assert len({row[1] for row in rows}|{int(miss['seed'])})==101
        writer=csv.writer(out,lineterminator='\n')
        writer.writerow('retry seed instance fe error firstbest'.split()+[f'e{i}' for i in range(16)]+['binary'])
        writer.writerows(rows)
    successes=[int(r[3]) for r in rows if float(r[4])<1e-8]
    print('Diagnostic only, on extra',miss['d'],miss['run'],'new hits',len(successes),
          'out of',len(rows),'median hit FE',statistics.median(successes) if successes else None)
