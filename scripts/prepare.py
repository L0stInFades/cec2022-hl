"""Obtain exact upstream inputs. No system packages are installed."""
from pathlib import Path
from hashlib import sha256
import subprocess as sp
import zipfile
import sys

p=Path("vendor")
p.mkdir(exist_ok=True)
build=Path("build")
build.mkdir(exist_ok=True)
src='https://raw.githubusercontent.com/P-N-Suganthan/2022-SO-BO/de20505283b76ec6bf17a2e8fc6052e655830691/'
def fetch(url,name,check):
    dest=p/name
    if not dest.exists():
        sp.run(['curl','-fsSL','--retry','4','--retry-all-errors',url,'-o',str(dest)],check=True)
    if sha256(dest.read_bytes()).hexdigest()!=check:
        sys.exit(f'Unexpected SHA-256 for {dest}')
    return dest

cec=fetch(src+'CEC2022.zip','cec.zip','dd46b9efcfe79253c1dc0cb0f09c7f0ed0e24d5eb235ee14ca09be29f7def626')
fetch(src+'2022-Full-Download.zip','full.zip','719226a17410b4c2227b282da3d4618e84d1b3cd9e555142cf044d658f9eeca3')
ide=fetch('https://staff.elka.pw.edu.pl/~rbiedrzy/publ/EA4EigOneQuarter.zip','EA4EigOneQuarter.zip','6cde1c76bdda49706fe28ccb055a52619631fc21a5066e296f18d514588b6571')
eigen=fetch('https://deb.debian.org/debian/pool/main/e/eigen3/libeigen3-dev_3.4.0-4_all.deb','eigen.deb','1a167bb381acb90c1d8450a8f3e66a09d216dbc64b33ac8a082a0912513ef939')
if not (p/'eigen/usr/include/eigen3/Eigen/Dense').exists():
    sp.run(['dpkg-deb','-x',str(eigen),str(p/'eigen')],check=True)
for z in (cec,ide):
    with zipfile.ZipFile(z) as f:
        f.extractall(p)
s=(p/'CEC2022/C-Code/cec22_test_func.cpp').read_text(encoding='latin1')
# Portability, ten data blocks in the files, and defined initial scratch memory.
s=s.replace('#include <WINDOWS.H>', '').replace('cf_num=12,','cf_num=10,')
s=s.replace('y=(double *)malloc(sizeof(double)  *  nx);','y=(double *)calloc(nx, sizeof(double));')
# Keep the original C arithmetic on the standard track. On synthetic instances
# use rotated input in F3 and the proper rotated subvector in the F7 hybrid.
def patch(before,after,count=1):
    global s
    assert s.count(before)==count, before
    s=s.replace(before,after)
patch('z[i]=pow(y[i]*y[i]+y[i+1]*y[i+1],0.5);',
      'double *u = dense ? z : y; z[i]=pow(u[i]*u[i]+u[i+1]*u[i+1],0.5);')
patch('&Mr[i*nx*nx],1,0);','&Mr[i*nx*nx],1,dense ? 1 : 0);',2)
(build/'cec.inc').write_text(s)
# Generate a driver with exactly the author's default constructor arguments.
s=(p/'EA4EigOneQuarter/ea4eig.cpp').read_text()
defaults=s[s.index('int popSize='):s.index('size_t dim=10;')]
ctor=s[s.index('Optimizer optimizer('):s.index('optimizer.optimize();')]
(build/'ide.inc').write_text(defaults+ctor+'optimizer.optimize();\n')
