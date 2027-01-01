"""Reproduce the published ranking, then insert a single frozen contender."""
import csv, hashlib, io, itertools, math, statistics as st, sys
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED
sys.path.insert(0,'scripts')
from run import seeds

version='v8' if '--v8' in sys.argv else ('v7' if '--v7' in sys.argv else 'v6')
root=Path('results')/(version if version!='v6' else '')
tasks=list(itertools.product((10,20),range(1,13)))
champ='EA4eigN100_10'
candidate='HL-'+version
N=30
key=(root/'holdout.key').read_text().strip()
signatures={Path(line.split()[1]).name:line.split()[0] for line in (root/'binaries.sha256').read_text().splitlines()}

def writer(name,header,rows):
    with (root/name).open('w',newline='') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(header.split())
        out.writerows(rows)

def load(solver,track):
    seen=set()
    data=defaultdict(dict)
    with (root/f'{solver}_{track}.csv').open() as file:
        for row in csv.DictReader(file):
            d,f,r,seed,inst,budget,fe,first=(int(row[k]) for k in 'd f run seed instance budget fe firstbest'.split())
            assert row['solver']==solver and row['track']==track and row['binary']==signatures[solver]
            assert (d,f) in tasks and 1<=r<=N and (d,f,r) not in seen
            seen.add((d,f,r))
            assert seeds(d,f,r,track,key)==(seed,inst)
            assert budget=={10:200000,20:1000000}[d] and 1<=first<=fe<=budget
            error=float(row['error'])
            assert math.isfinite(error) and error>=0 and (fe==budget or error<1e-8)
            if error<1e-8: assert first==fe
            vals=[float(row['e'+str(k)]) for k in range(16)]
            assert all(math.isfinite(v) for v in vals)
            assert vals==sorted(vals,reverse=True) and vals[-1]==max(error,1e-8)
            data[d,f][r]=(error,fe,vals,inst,seed)
    assert len(seen)==N*len(tasks)
    return {k:[v[i] for i in range(1,N+1)] for k,v in data.items()}

def entries(data):
    return {k:[(0. if r[0]<1e-8 else r[0],r[1]) for r in data[k]] for k in tasks}

def matrix(book,sheet):
    with ZipFile(io.BytesIO(book)) as z:
        doc=ET.fromstring(z.read(f'xl/worksheets/sheet{sheet}.xml'))
        return [[float(c.findtext('{*}v')) for c in row.findall('{*}c')] for row in doc.findall('.//{*}row')]

def archive():
    # Use the organizer's comparison workbooks, including their historical
    # FE conventions, exactly as consumed by Comparison/ranking.m.
    z=ZipFile('vendor/full.zip')
    assert hashlib.sha256(Path('vendor/full.zip').read_bytes()).hexdigest()=='719226a17410b4c2227b282da3d4618e84d1b3cd9e555142cf044d658f9eeca3'
    hist=defaultdict(dict)
    for path in z.namelist():
        if '/Comparison/' not in path or not path.endswith('.xlsx'):continue
        content=z.read(path)
        if path.endswith('Ranking.xlsx'):
            totals=matrix(content,2)[1:]
            strings=ET.fromstring(ZipFile(io.BytesIO(content)).read('xl/sharedStrings.xml'))
            names=[''.join(si.itertext()) for si in strings]
            ref={names[int(r[1])]:tuple(r[2:4]) for r in totals}
            continue
        name,d=Path(path).stem.rsplit('_',1)
        e,fe=matrix(content,1),matrix(content,2)
        assert len(e)==len(fe)==30
        for f in range(1,13):
            hist[name][int(d),f]=[(a[f-1],b[f-1]) for a,b in zip(e,fe)]
    assert len(hist)==13 and set(hist)==set(ref)
    return dict(hist),ref

def compare(a,b,paired=False):
    pairs=zip(a,b) if paired else itertools.product(a,b)
    w=t=l=0
    for x,y in pairs:
        if x<y:w+=1
        elif x>y:l+=1
        else:t+=1
    return w,t,l

def score(wtl):return wtl[0]+wtl[1]*.5

def rank(hist,ref):
    pts={a:[0,0] for a in hist}
    for a,b in itertools.combinations(hist,2):
        for k in tasks:
            i=k[0]//10-1
            x=score(compare(hist[a][k],hist[b][k]))
            pts[a][i]+=x
            pts[b][i]+=N*N-x
    # Historical MATLAB concatenates decimal IDs without a delimiter, e.g.
    # S111 denotes both (1,11) and (11,1). Reproduce the overwrites first.
    order=['Co-PPSO',champ,'IMPML-SHADE','IUMOEAII','jSObinexpEig','MTT_SHADE',
           'NL-SHADE-LBC','NL-SHADE-RSP-MID','OMCSOMA','S_LSHADE_DP','SPHH_Ensemble','ZOCMAES','NLSOMACLP']
    legacy={}
    for ia,ib in itertools.combinations(range(1,14),2):
        a,b=order[ia-1],order[ib-1]
        for d in (10,20):
            v=sum(score(compare(hist[a][k],hist[b][k])) for k in tasks if k[0]==d)
            legacy[d,str(ia)+str(ib)]=v
            legacy[d,str(ib)+str(ia)]=10800-v
    for i,a in enumerate(order,1):
        for d in (10,20):
            value=sum(legacy[d,str(i)+str(j)] for j in range(1,14) if i!=j)
            assert value==ref[a][d//10-1], (a,d,value,ref[a])
    print('Reproduced all 26 original subtotals including the MATLAB ID collision')
    assert [a for a in hist if tuple(pts[a])!=ref[a]]==['Co-PPSO']
    print('Co-PPSO published and collision-free',ref['Co-PPSO'],pts['Co-PPSO'])
    old={a:sum(pts[a]) for a in hist}
    pts[candidate]=[0,0]
    individual=[]
    for a in hist:
        for k in tasks:
            i=k[0]//10-1
            x=score(compare(hl[k],hist[a][k]))
            individual.append((a,*k,x,900-x))
            pts[candidate][i]+=x
            pts[a][i]+=N*N-x
    writer('historical_pairs.csv','opponent d f hl_score opponent_score',individual)
    order=sorted(pts,key=lambda name:-sum(pts[name]))
    rows=[]
    for i,a in enumerate(order,1):
        scores=[row[3] for row in individual if row[0]==a]
        rows.append((i,a,sum(ref[a]) if a in ref else '',old.get(a,''),*pts[a],sum(pts[a]),*([sum(scores),sum(s>450 for s in scores),sum(s==450 for s in scores),sum(s<450 for s in scores)] if scores else ['']*4)))
    writer('historical_ranking.csv','new_rank name published_total corrected_total new_D10 new_D20 new_total hl_vs_name hl_wins hl_ties hl_losses',rows)
    assert sum(map(sum,pts.values()))==len(tasks)*N*N*math.comb(len(pts),2)
    print(*rows[:3],sep='\n')
    print('Against original winner',next(r for r in rows if r[1]==champ))

def summarize(track,h,i):
    a,b=entries(h),entries(i)
    paired=track=='holdout'
    counts=Counter()
    rows=[]
    def metrics(v):
        err=[r[0] for r in v]
        good=[r[1] for r in v if r[0]<1e-8]
        return (len(good),st.median(err),st.median(good) if good else '',min(err),max(err),st.mean(err),st.stdev(err),sum(r[1] for r in v))
    for k in tasks:
        assert all(x[3:]==y[3:] for x,y in zip(h[k],i[k]))
        w,t,l=compare(a[k],b[k],paired)
        counts.update({'W':w,'T':t,'L':l,'taskW':w>l,'taskT':w==l,'taskL':w<l})
        rows.append((track,*k,w,t,l,(w+.5*t)/(w+t+l),*metrics(h[k]),*metrics(i[k])))
    for label,raw in [('hl',h),('ide',i)]:
        counts[label+'_hit']=sum(v[0]<1e-8 for a0 in raw.values() for v in a0)
        counts[label+'_fe']=sum(v[1] for a0 in raw.values() for v in a0)
    print(track,dict(counts),'score_rate',(counts['W']+counts['T']/2)/(counts['W']+counts['L']+counts['T']))
    return rows

def package(h):
    with ZipFile(root/f'HL{version}_CEC22.zip','w') as z:
        for d,f in tasks:
            out=[]
            for k in range(17):
                row=[(r[2][k] if k<16 else r[1]) for r in h[d,f]]
                out.append(' '.join(format(x,'.17g') for x in row)+'\n')
            z.writestr(ZipInfo(f'HL{version}_{f}_{d}.txt'),''.join(out),compress_type=ZIP_DEFLATED)
    with ZipFile(root/f'HL{version}_CEC22.zip') as z:
        assert len(z.namelist())==24
        for d,f in tasks:
            mat=[list(map(float,x.split())) for x in z.read(f'HL{version}_{f}_{d}.txt').splitlines()]
            assert len(mat)==17 and all(len(r)==30 for r in mat)
            assert list(zip(*mat))==[tuple(v[2]+[v[1]]) for v in h[d,f]]

if __name__=='__main__':
    h=load('hl','official')
    hl=entries(h)
    hist,ref=archive()
    rank(hist,ref)
    package(h)
    rows=summarize('official',h,load('ide','official'))
    if '--official' not in sys.argv:
        rows+=summarize('holdout',load('hl','holdout'),load('ide','holdout'))
    suffix='hits median_error median_hit_fe best worst mean sd total_fe'.split()
    fields=' '.join(s+'_'+f for s in ('hl','ide') for f in suffix)
    writer('summary.csv','track d f wins ties losses score_rate '+fields,rows)
