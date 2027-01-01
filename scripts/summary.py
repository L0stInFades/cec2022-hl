import csv,sys,statistics as st
from collections import defaultdict

def load(path):
    data=defaultdict(list)
    for r in csv.DictReader(open(path)):
        data[int(r['d']),int(r['f'])].append((float(r['error']),int(r['fe']),int(r['run'])))
    return data

def report(data):
    print(' D  F   hits     best     median      worst   hit_median_FE')
    for (d,f),v in sorted(data.items()):
        x=[a[0] for a in v]
        hits=[b for a,b,_ in v if a<1e-8]
        print(f'{d:2} {f:2}  {len(hits):2}/{len(x):2}  {min(x):9.3g} {st.median(x):10.4g} {max(x):10.3g}  {st.median(hits) if hits else "-"}')
if __name__=='__main__':
    for name in sys.argv[1:]:
        print(name)
        report(load(name))
