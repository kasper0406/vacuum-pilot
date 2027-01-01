"""Descriptive file-pair variation and repeated single-site hits in the shifted tail."""
from collections import Counter
import numpy as np
from inputs import RESULT
from forward import s,save,read,CUT


def variation():
    files = read(RESULT/'files.csv')
    hours = np.array([int(a['live'])/3600 for a in files])
    counts = np.array([[int(a['real_n']),int(a['shift_n'])/45] for a in files])
    rng = np.random.default_rng(390202714)
    ix = rng.integers(0,len(hours),size=(20000,len(hours)))
    rates = counts[ix].sum(axis=1)/hours[ix].sum(axis=1)[:,None]
    low,high = np.percentile(rates[:,0]-rates[:,1],[2.5,97.5])
    central = counts.sum(axis=0)/hours.sum()
    summary = dict(real_hour=central[0],background_hour=central[1],gap=central[0]-central[1],
                   descriptive_low=low,descriptive_high=high)
    save(RESULT/'variation.csv',[summary])
    print(summary)
    peak = float(read(RESULT/'real.csv')[0]['score'])
    data = read(RESULT/'passing.csv.gz')
    table = []
    for group in ('real','shift'):
        rows = [a for a in data if (int(a['shift'])==0)==(group=='real')]
        for threshold,rule in [('floor',lambda v:v>s.FLOOR),('peak',lambda v:v>=peak),('rate',lambda v:v>CUT)]:
            tail = [a for a in rows if rule(float(a['score']))]
            summary = dict(group=group,threshold=threshold,n=len(tail))
            for k in ('second','other','file'):
                c = Counter(a[k] for a in tail)
                summary[k+'_distinct'] = len(c)
                summary[k+'_largest_count'] = max(c.values(),default=0)
            table.append(summary)
    save(RESULT/'reuse.csv',table)


if __name__=='__main__':
    variation()
