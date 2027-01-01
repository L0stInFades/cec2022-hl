"""Audit all six active F12 transformations before scaling or component bias."""
from pathlib import Path
import csv, sys
import subprocess as sp
import tempfile
base=Path('results/v8')
rows=[]
files=[base/'hl_holdout.csv',base/'hl_extra.csv',Path('results/resurvey/hl.csv')]
expected=3060
if '--all' in sys.argv:
    files.extend(Path('results/offset',f'hl_{d}.csv') for d in (10,20))
    expected+=6000
for file in files:
    with file.open() as stream:
        rows.extend((int(r['d']),int(r['instance'])) for r in csv.DictReader(stream) if r['f']=='12')
assert len(rows)==len({r[1] for r in rows})==expected
src=Path('build/cec.inc').read_text()
body=src.split('void cf07 (double *x',1)[1].split('cf_cal(x, f,',1)[0]
assert body.count('&Os[i*nx],&Mr[i*nx*nx],1,r_flag);')==6
assert 'cf07(&x[i*nx],&f[i],nx,OShift,M,1);' in src
code=Path('audit/geometry.cpp').read_text()
needle='        instances++;'
assert code.count(needle)==1 and code.count('instances==720')==1
code=code.replace('instances==720',f'instances=={expected}').replace(needle,needle+'''
        check(f==12);
        decltype(&hgbat_func) components[6]={hgbat_func,rastrigin_func,schwefel_func,
                                            bent_cigar_func,ellips_func,escaffer6_func};
        for(int k=0;k<6;k++){
            double x[20],a,b;
            for(int j=0;j<d;j++) x[j]=OShift[k*d+j]+3.7*(j%3-1);
            components[k](x,&a,d,OShift+k*d,M+k*d*d,1,1);
            components[k](x,&b,d,OShift+k*d,M+k*d*d,1,0);
            check(std::isfinite(a) && std::isfinite(b) && a!=b);
        }''')
with tempfile.TemporaryDirectory(dir='build') as tmp:
    folder=Path(tmp).resolve()
    (folder/'blocks.cpp').write_text(code)
    sp.run(['/usr/bin/g++','-std=c++20','-O2','-march=native','-ffp-contract=off','-fno-math-errno',
            '-Isrc','-Ibuild','-Wno-unused-result','-Wno-return-type',folder/'blocks.cpp','-o',folder/'blocks'],check=True)
    result=sp.check_output([folder/'blocks'],cwd='vendor/CEC2022/C-Code',text=True,
                           input=''.join(f'{d} 12 {inst}\n' for d,inst in rows))
    print(result,end='')
    print('nonidentity_component_values_before_scaling',len(rows)*6)
