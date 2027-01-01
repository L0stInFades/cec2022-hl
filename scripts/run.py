"""Run each optimizer in a fresh process, logging every completed run."""
from pathlib import Path
import argparse, concurrent.futures as cf, hashlib, itertools, random, subprocess, time
cwd=Path('vendor/CEC2022/C-Code')
def seeds(d,f,r,track,key):
    if track=='official':
        # TR section 2.1, one-based run IDs, then subtract one for Python.
        arr=(cwd/'input_data/Rand_Seeds.txt').read_text().split()
        return int(float(arr[(d//10*f*30+r-30)%1000])),0
    def get(label,bits=32):
        return int.from_bytes(hashlib.sha256(f'{label}-{track}-{key}-{d}-{f}-{r}'.encode()).digest()[:bits//8],'little')
    return get('optimizer'),(get('landscape',64) or 1) if track!='fixed' else 0

def main():
    p=argparse.ArgumentParser()
    p.add_argument('solver')
    p.add_argument('track',choices=['official','fixed','dev','holdout'])
    p.add_argument('output',type=Path)
    p.add_argument('-k','--key',default='0')
    p.add_argument('-n',type=int,default=30)
    p.add_argument('-j',type=int,default=6)
    p.add_argument('-d',type=int,nargs='+',default=[10,20])
    p.add_argument('-f',type=int,nargs='+',default=list(range(1,13)))
    p.add_argument('-b',type=int,default=0)
    a=p.parse_args()
    exe=Path('build',a.solver).resolve()
    signature=hashlib.sha256(exe.read_bytes()).hexdigest()
    def run(task):
        d,f,r=task
        seed,instance=seeds(d,f,r,a.track,a.key)
        budget=a.b or {10:200000,20:1000000}[d]
        args=[exe,*map(str,[d,f,seed,instance,budget])]
        s=subprocess.check_output(args,cwd=cwd,text=True,timeout=300).strip()
        assert len(s.split(','))==19, (task,s)
        return f'{a.solver},{a.track},{d},{f},{r},{seed},{instance},{budget},{s},{signature}'
    tasks=list(itertools.product(a.d,a.f,range(1,a.n+1)))
    random.Random(198).shuffle(tasks)
    start=time.time()
    with a.output.open('x') as out,cf.ThreadPoolExecutor(a.j) as pool:
        print('solver,track,d,f,run,seed,instance,budget,fe,error,firstbest,'+','.join('e'+str(i) for i in range(16))+',binary',file=out)
        for i,row in enumerate(pool.map(run,tasks),1):
            print(row,file=out,flush=True)
            if i%100==0 or i==len(tasks):
                print(a.output,i,round(time.time()-start,2),flush=True)
    assert hashlib.sha256(exe.read_bytes()).hexdigest()==signature
if __name__=='__main__': main()
