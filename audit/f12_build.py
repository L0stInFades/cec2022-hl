"""Build the frozen comparison arms in isolation. Only the four transfer
tests change the judge. They are synthetic and cannot enter CEC rankings."""
from pathlib import Path
import hashlib, subprocess as sp
from concurrent.futures import ThreadPoolExecutor

CXX=['/usr/bin/g++','-std=c++20','-O3','-march=native','-fno-math-errno','-ffp-contract=off','-DNDEBUG','-Ibuild','-Isrc','-Wall','-Wextra']
main=Path('src/hl.cpp').read_text()
sec=Path('src/section.hpp').read_text()
judge=Path('src/judge.cpp').read_text()
cec=Path('build/cec.inc').read_text()

def edit(text,old,new):
    assert text.count(old)==1,old
    return text.replace(old,new)

def build(name):
    out=Path('build',name)
    folder=Path('build/f12',name)
    folder.mkdir(exist_ok=True,parents=True)
    if name=='v7base':
        # Rebuild the predecessor, without checking it out over the candidate.
        for f in sp.check_output(['git','ls-tree','-r','--name-only','hl-v7-freeze','src'],text=True).splitlines():
            (folder/Path(f).name).write_bytes(sp.check_output(['git','show','hl-v7-freeze:'+f]))
        sp.run(CXX+['-c',folder/'hl.cpp','-o','build/f12/prev.o'],check=True)
        sp.run(['/usr/bin/g++','build/judge.o','build/f12/prev.o','-o',out],check=True)
    elif name in ['random_plane','no_balance']:
        s=sec
        if name=='random_plane':
            # Same probe cost and screening as the candidate. Change only
            # the direction used for each survey, leaving its norm irrelevant.
            s=edit(s,'Point p=survey(unit(grads[j]),sec.normal);',
                   'V r=gauss(); Point p=survey(unit(r-dot(r,sec.normal)*sec.normal),sec.normal);')
        else:
            s=edit(s,'Point prev=best;','')
            s=edit(s,'if(best<prev || p.f<best.f+1e-6)p=balance(best);','')
            s=edit(s,'else if(j==0 || p.f<prev.f+.05*abs(prev.f))p=balance(p);','')
        (folder/'hl.cpp').write_text(main)
        (folder/'section.hpp').write_text(s)
        sp.run(CXX+['-c',folder/'hl.cpp','-o','build/f12/prev.o'],check=True)
        sp.run(['/usr/bin/g++','build/judge.o','build/f12/prev.o','-o',out],check=True)
    else:
        # The frozen optimizer object sees only evaluate(x) in these tests.
        start=cec.index('void cf07 (double *x')
        s=cec[start:]
        if name=='radii':
            s=edit(s,'double delta[6] = {10,20,30,40,50,60};',
                     '''double delta[6] = {10,20,30,40,50,60};
                     for(int j=0;j<6;j++) delta[j]*=1+0.15*Os[8*nx+j]/80.;''')
        elif name=='laplace':
            s=edit(s,'exp(-w[i]/2.0/nx/pow(delta[i],2.0))','exp(-sqrt(w[i]/nx)/delta[i])')
        elif name=='ellipsoid':
            s=edit(s,'w[i]+=pow(x[j]-Os[i*nx+j],2.0);',
                 '''{
                    double z=0;
                    for(int k=0;k<nx;k++) z+=M[i*nx*nx+j*nx+k]*(x[k]-Os[i*nx+k]);
                    w[i]+=(0.5+j/double(nx-1))*z*z;
                }''')
        elif name=='decoy':
            # Remove the Schwefel discontinuities. The independent plane
            # has fixed height and orientation from an unused random block.
            # The side that contains the reference optimum is left unpenalized.
            s=edit(s,'schwefel_func(x,&fit[i],nx,&Os[i*nx],&Mr[i*nx*nx],1,r_flag);',
                     'rastrigin_func(x,&fit[i],nx,&Os[i*nx],&Mr[i*nx*nx],1,r_flag);')
            s=edit(s,'cf_cal(x, f, nx, Os, delta,bias,fit,cf_num);','''cf_cal(x, f, nx, Os, delta,bias,fit,cf_num);
                double y1=0,y2=0;
                for(int j=0;j<nx;j++){
                    y1+=Mr[6*nx*nx+j]*Os[j];
                    y2+=Mr[6*nx*nx+j]*x[j];
                }
                if(y1*y2<0) f[0]+=60;''')
        else:raise ValueError(name)
        (folder/'judge.cpp').write_text(judge)
        (folder/'cec.inc').write_text(cec[:start]+s)
        sp.run(CXX[:-2]+['-Wno-unused-result','-c',folder/'judge.cpp','-o',folder/'judge.o'],check=True)
        sp.run(['/usr/bin/g++',folder/'judge.o','build/f12/solver.o','-o',out],check=True)
        sp.run(['/usr/bin/g++',folder/'judge.o','build/f12/prev.o','-o',Path('build',name+'_v7')],check=True)
    print(name,hashlib.sha256(out.read_bytes()).hexdigest(),flush=True)

if __name__=='__main__':
    Path('build/f12').mkdir(exist_ok=True)
    sp.run(CXX+['-c','src/hl.cpp','-o','build/f12/solver.o'],check=True)
    sp.run(['/usr/bin/g++','build/judge.o','build/f12/solver.o','-o','build/f12/control'],check=True)
    assert Path('build/f12/control').read_bytes()==Path('build/hl').read_bytes()
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(build,['v7base','random_plane','no_balance']))
        list(pool.map(build,['laplace','ellipsoid','decoy','radii']))
