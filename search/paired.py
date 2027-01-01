"""Exploratory paired file bootstrap for the matched-rate comparison.
Resample file pairs and recompute the shifted count thresholds in each resample.
"""
import numpy as np
from survey import DATES,OUT,save,read,FLOOR
from analysis import exposure
from radiation import COUNT,KINDS,LEVELS


def run():
    t = np.array([exposure()[g] for g in DATES])
    meta = {(k,float(l)):j for j,(k,l) in enumerate((k,l) for k in KINDS for l in LEVELS)}
    packets = []
    for tag in ('noise','shifted'):
        rows = [r for r in read(OUT/f'{tag}.csv.gz') if int(r['shift'])]
        packets.append([np.array([float(r['score']) for r in rows if int(r['file'])==g]) for g in DATES])
    arrays = []
    for tag in ('injections','extended'):
        a = np.full((len(DATES),len(meta),COUNT),-1.)
        for r in read(OUT/f'{tag}.csv.gz'):
            if not int(r['pre']) and abs(float(r['error']))<=.05:
                a[DATES.index(int(r['file'])),meta[r['kind'],float(r['hrss22'])],int(r['trial'])] = float(r['score'])
        arrays.append(a)
    out = []
    rng = np.random.default_rng(390202706)
    # Resampling files creates exact ties at the cut. For a common count allow
    # only a boundary achievable by both sets, as in the paired point comparison.
    for sample in rng.integers(0,len(DATES),size=(2000,len(DATES))):
        vals = [np.sort(np.concatenate([bank[i] for i in sample]))[::-1] for bank in packets]
        total = t[sample].sum()
        n = min(total*45*3//3600,*map(len,vals))
        while any(n<len(v) and v[n]==v[n-1] for v in vals):
            n -= 1
        cuts = [v[n] if n<len(v) else FLOOR for v in vals]
        eff = [(t[sample]@(a[sample]>c).mean(2))/total for a,c in zip(arrays,cuts)]
        out.append(eff[1]-eff[0])
    q = np.percentile(out,[2.5,50,97.5],axis=0)
    save(OUT/'paired.csv',[dict(kind=k,hrss22=l,low=q[0,j],median=q[1,j],high=q[2,j])
                           for (k,l),j in meta.items()])


if __name__ == '__main__':
    run()
