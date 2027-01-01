"""Rebuild the geometry check for the extra set, replay v8 on every F12 row."""
import argparse
import csv
import hashlib
import os
from pathlib import Path
import subprocess as sp
import tempfile

def records(path):
    with path.open() as stream:
        return sorted((row for row in csv.reader(stream) if row[3]=='12'),
                      key=lambda row: (int(row[2]),int(row[4])))

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory',type=Path,default=Path('.'),help='independent build of hl-v8-freeze')
    parser.add_argument('-j',type=int,default=4)
    args=parser.parse_args()
    root=args.directory.resolve()
    data=Path('results/v8')
    key=(data/'holdout.key').read_text().strip()
    expected=(data/'binaries.sha256').read_text().split()[0]
    assert hashlib.sha256((root/'build/hl').read_bytes()).hexdigest()==expected
    env={a:b for a,b in os.environ.items() if a not in ('HL_TRACE','AUDIT_BENCH')}
    with tempfile.TemporaryDirectory(dir='build') as tmp:
        tmp=Path(tmp).resolve()
        # Only the required number of rows changes from the registered check.
        code=(root/'audit/geometry.cpp').read_text()
        assert code.count('instances==720')==1
        (tmp/'geometry.cpp').write_text(code.replace('instances==720','instances==1000'))
        sp.run(['/usr/bin/g++','-std=c++20','-O2','-march=native','-ffp-contract=off',
                '-fno-math-errno','-Isrc','-Ibuild','-Wno-unused-result','-Wno-return-type',
                tmp/'geometry.cpp','-o',tmp/'geometry'],cwd=root,check=True)
        samples=records(data/'hl_extra.csv')
        inp=''.join(f'{r[2]} 12 {r[6]}\n' for r in samples)
        geom=sp.check_output([tmp/'geometry'],cwd=root/'vendor/CEC2022/C-Code',input=inp,text=True,env=env)
        print(geom,end='',flush=True)
        for arm,n in [('extra',500),('official',30),('holdout',30)]:
            track='holdout' if arm=='extra' else arm
            secret=key+'/extra' if arm=='extra' else key
            path=tmp/(arm+'.csv')
            sp.run(['python3','scripts/run.py','hl',track,path,'-k',secret,'-j',str(args.j),
                    '-n',str(n),'-f','12'],cwd=root,env=env,check=True,stdout=sp.DEVNULL)
            actual=records(path)
            assert len(actual)==2*n and actual==records(data/f'hl_{arm}.csv'),arm
            print(arm,'F12',len(actual),'exact replays',flush=True)
if __name__=='__main__':main()
