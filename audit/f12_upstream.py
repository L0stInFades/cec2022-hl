"""Verify v8 or secondary F12 queries against pristine CEC C-Code and measure final distance."""
import argparse, csv, hashlib, os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import statistics
import subprocess as sp
import zipfile

folder=Path('vendor/CEC2022/C-Code')
upstream=folder/'cec22_test_func.cpp'
data=Path('results/v8')
exe=Path('build/f12-upstream').resolve()
env={k:v for k,v in os.environ.items() if k not in ('HL_TRACE','AUDIT_BENCH')}

def compile_driver(source,solver):
    folder_out=Path('build/verify-'+solver)
    folder_out.mkdir(exist_ok=True)
    obj=folder_out/'check.o'
    test=folder_out/'identical'
    with zipfile.ZipFile('vendor/cec.zip') as archive:
        assert archive.read('CEC2022/C-Code/cec22_test_func.cpp')==upstream.read_bytes()
    flags=['/usr/bin/g++','-std=c++20','-O3','-march=native','-fno-math-errno','-ffp-contract=off',
           '-DNDEBUG','-Ibuild','-Isrc']
    Path('build/WINDOWS.H').write_text('')
    sp.run(flags+['-Wall','-Wextra','-c',source,'-o',obj],check=True)
    sp.run(['/usr/bin/g++','build/judge.o',obj,'-o',test],check=True)
    sha=hashlib.sha256(test.read_bytes()).hexdigest()
    expect={Path(name).name:h for h,name in (line.split() for line in (data/'binaries.sha256').read_text().splitlines())}
    assert sha==expect[solver]
    sp.run(flags+['-Wno-unused-result','-Wno-return-type','audit/f12_upstream.cpp',upstream,
                  obj,'-o',exe],check=True)

def verify(item):
    arm,row=item
    args=[exe,row['d'],row['seed'],row['instance']]
    result=sp.check_output(args,cwd=folder,env=env,timeout=300,text=True)
    fe,err,linf,l2=result.split()
    if (int(fe),float(err))!=(int(row['fe']),float(row['error'])):
        raise ValueError((item,result))
    return arm,int(row['d']),int(row['run']),int(fe),float(err),float(linf),float(l2)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('-j',type=int,default=4)
    other=parser.add_mutually_exclusive_group()
    for name in ('resurvey','offset'):
        other.add_argument('--'+name,dest='arm',action='store_const',const=name)
    args=parser.parse_args()
    if args.arm:
        data=Path('results')/args.arm
        exe=Path('build',args.arm+'-upstream').resolve()
        compile_driver(f'build/independent-{args.arm}/src/hl.cpp',args.arm)
        tracks={'resurvey':['resurvey.csv']} if args.arm=='resurvey' else {'offset':['offset_10.csv','offset_20.csv']}
    else:
        compile_driver('src/hl.cpp','hl')
        tracks={arm:[f'hl_{arm}.csv'] for arm in ('official','holdout','extra')}
    todo=[]
    for track,names in tracks.items():
        for name in names:
            with (data/name).open() as stream:
                todo.extend((track,r) for r in csv.DictReader(stream) if r['f']=='12')
    assert len(todo)=={None:1120,'resurvey':2000,'offset':6000}[args.arm]
    with ThreadPoolExecutor(args.j) as pool:
        rows=sorted(pool.map(verify,todo))
    with (data/'f12_distance.csv').open('w',newline='') as stream:
        writer=csv.writer(stream,lineterminator='\n')
        writer.writerow('arm d run fe error linf l2'.split())
        writer.writerows(rows)
    print('Exact query matches',sum(r[3] for r in rows),'in',len(rows),'runs')
    for arm in tracks:
        for d in (10,20):
            hits=[r[5] for r in rows if r[:2]==(arm,d) and r[4]<1e-8]
            print(arm,d,len(hits),'hits, median and max coordinate error',statistics.median(hits),max(hits))
