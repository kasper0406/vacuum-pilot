"""Descriptive checks on file variation, repeated background seconds and label proximity."""
from collections import Counter
import numpy as np
from survey import OUT,read,save,SHIFTS
from analysis import timing
from inspect_peaks import labels,associations


def variation():
    files = read(OUT/'files.csv')
    data = read(OUT/'noise.csv.gz')
    hours = np.array([int(a['live'])/3600 for a in files])
    paired = np.array([[int(a['n']),int(a['n_shift'])/45] for a in files])
    idx = np.random.default_rng(390202705).integers(0,len(hours),size=(20000,len(hours)))
    rates = paired[idx].sum(1)/hours[idx].sum(1)[:,None]
    gap = rates[:,0]-rates[:,1]
    central = paired.sum(0)/hours.sum()
    print('rates per hour, real - shifted and file bootstrap interval',central,
          central[0]-central[1],np.percentile(gap,[2.5,97.5]))
    groups = labels()
    summary = []
    for mode in ('real','shift'):
        rows = [a for a in data if (int(a['shift'])==0)==(mode=='real')]
        sites = [Counter(),Counter()]
        matches = Counter()
        n = 0
        for a in rows:
            near = False
            for j,(det,t) in enumerate(zip(('H1','L1'),timing(a))):
                sites[j][a[['second','other'][j]]] += 1
                for m in associations(groups,det,t):
                    if m['eligible'] and abs(m['offset_ms'])<=100:
                        matches[det,m['gravityspy_id']] += 1
                        near = True
            n += int(near)
        summary.append(dict(group=mode,seconds=len(rows),near_label=n,unique_labels=len(matches),
                        distinct_H=len(sites[0]),distinct_L=len(sites[1]),
                        most_reused_H=max(sites[0].values()),most_reused_L=max(sites[1].values())))
    print(summary)
    save(OUT/'diagnostics.csv',summary)


if __name__ == '__main__':
    variation()
