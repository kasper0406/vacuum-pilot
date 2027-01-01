"""Exploratory count diagnostics. These thresholds were examined after seeing the results."""
from collections import defaultdict,Counter
from concurrent.futures import ProcessPoolExecutor
import sys
import numpy as np
from inputs import RESULT
from forward import s,r,d,banks,save,read
from run_search import masks
from direction import direction
from tables import timing
from peak_checks import nearby,matches

CUTS = (s.FLOOR,*range(16,26))


def process(group):
    g,targets = group
    x,blocks,_ = masks(g)
    grouped = defaultdict(list)
    for a in targets:
        grouped[int(a['block'])].append(a)
    out = []
    b = banks()[1]
    for i,rows in grouped.items():
        w = r.pool(blocks[i])
        buf = s.windows(x,i)
        for start in range(0,len(rows),8):
            batch = rows[start:start+8]
            h,l = [np.array([int(a[k])-g-i-2 for a in batch]) for k in ('second','other')]
            f,v = direction(s.recenter(buf,h,l),w,b)
            for a,pos,neg in zip(batch,f,v):
                assert pos+.005>=float(a['score'])
                t,u = timing(a)
                out.append(dict(file=g,block=i,shift=int(a['shift']),H=t,L=u,
                                score=a['score'],forward=pos,reverse=neg,ratio=pos/neg))
    return out


def attach(data):
    targets = defaultdict(list)
    for a in data:
        if float(a['score'])>19:
            targets[int(a['file'])].append(a)
    out = []
    with ProcessPoolExecutor(3) as pool:
        for group in pool.map(process,targets.items()):
            out.extend(group)
    groups = nearby()
    for a in out:
        labels = [z for site,t in [('H1',a['H']),('L1',a['L'])] for z in matches(groups,site,t)]
        a['label_100ms'] = int(any(abs(z['dt_ms'])<=100 for z in labels))
        a['label_1s'] = int(bool(labels))
    save(RESULT/'midrange.csv',out)


def describe():
    rows = read(RESULT/'midrange.csv')
    checks = [
        ('above19',lambda a:True),
        ('above19_rising',lambda a:float(a['ratio'])>1),
        ('above19_strong_preference',lambda a:float(a['ratio'])>=2),
        ('above19_label100',lambda a:int(a['label_100ms'])),
        ('above19_label1s',lambda a:int(a['label_1s'])),
        ('above19_rising_no_label1s',lambda a:float(a['ratio'])>1 and not int(a['label_1s']))]
    out = []
    for tag,keep in checks:
        n = Counter(int(a['shift']) for a in rows if keep(a))
        shifts = [n[k] for k in s.SHIFTS[1:]]
        entry = dict(selection=tag,real=n[0],mean=np.mean(shifts),low=min(shifts),
                   high=max(shifts),ge=sum(x>=n[0] for x in shifts))
        out.append(entry)
        print(entry)
    save(RESULT/'midrange_counts.csv',out)


def scan(data):
    # Descriptive comparison across all the inspected cuts. Apply the same scan
    # to each pseudo-foreground. Exchangeability is approximate, not guaranteed.
    counts = np.zeros((len(s.SHIFTS),len(CUTS)),int)
    index = {k:j for j,k in enumerate(s.SHIFTS)}
    for a in data:
        counts[index[int(a['shift'])]] += float(a['score'])>np.array(CUTS)
    z = (counts-counts.mean(axis=0))/counts.std(axis=0,ddof=1)
    peak = z.max(1)
    save(RESULT/'count_scan.csv',[dict(shift=k,maximum_z=peak[j],**{f'gt_{c}':n for c,n in zip(CUTS,counts[j])})
                                   for j,k in enumerate(s.SHIFTS)])
    print('count ranks across cuts',[(k,int(c[0]),round(c[1:].mean(),2),int(sum(c>=c[0]))) for k,c in zip(CUTS,counts.T)])
    print('max count z rank',sum(peak>=peak[0]),len(peak))


if __name__=='__main__':
    data = read(RESULT/'passing.csv.gz')
    if '--run' in sys.argv:
        attach(data)
    describe()
    scan(data)
