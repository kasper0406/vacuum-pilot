"""Reproduce the pre-specified comparisons from archived scores, without raw strain."""
from collections import Counter, defaultdict
import json
import numpy as np
from scipy.stats import chi2
from survey import DATES, HIGH, FLOOR, OUT, SHIFTS, read, save, d
from radiation import COUNT, KINDS, LEVELS


def exposure():
    return {int(row['file']):int(row['live']) for row in read(OUT/'live.csv')}


def ordered(rows):
    return sorted(rows,key=lambda a:(-float(a['score']),int(a['second'])))


def shape(k):
    if k < 30:
        return 'log',1.,[1.5,2.,3.,4.,5.,6.,7.,8.,9.,10.][k//3],(-.5,0.,.5)[k%3]
    assert 66 <= k < 138
    return 'power',(1.,1.3,1.6,1.9)[(k-66)//18],np.geomspace(1.5,10,18)[(k-66)%18],0.


def timing(row):
    t = int(row['second'])+int(float(row['sample']))/d.RATE
    u = int(row['other'])+(int(float(row['sample']))+int(float(row['delay'])))/d.RATE
    return t,u


def summarize(rows,live):
    hours = sum(live.values())/3600.
    by_shift = {int(s):[] for s in SHIFTS}
    for row in rows:
        by_shift[int(row['shift'])].append(row)
    summary = []
    for s,group in by_shift.items():
        best = ordered(group)[0]
        summary.append(dict(shift=s,live_hours=hours,n=len(group),per_hour=len(group)/hours,
            high=sum(float(a['score'])>HIGH for a in group),
            maximum=float(best['score']),second=int(best['second']),other=int(best['other'])))
    save(OUT/'shifts.csv',summary)
    zero = ordered(by_shift[0])
    bg = [r for r in rows if int(r['shift'])]
    save(OUT/'unshifted.csv',zero)
    candidates = []
    for i,row in enumerate(zero[:5],1):
        q = float(row['score'])
        name,p,a,beta = shape(int(float(row['shape'])))
        h,l = timing(row)
        k = sum(s['maximum']>=q for s in summary[1:])
        tail = [a for a in bg if float(a['score'])>=q]
        b = float(row['near'])
        candidates.append(dict(rank=i,score=q,H=h,L=l,lag_ms=1000*(l-h),family=name,p=p,a=a,
            beta=beta,Hpower=float(row['win_H']),Lpower=float(row['win_L']),
            penalized=int(q<float(row['R'])),binary_gap='' if b<0 else float(row['lognet'])-b,
            shifts_ge=k,rank_fraction=(1+k)/len(SHIFTS),seconds_ge=len(tail),
            hours_per_bg=hours*(len(SHIFTS)-1)/len(tail) if tail else 'inf',
            distinct_H=len(set(t['second'] for t in tail)),distinct_L=len(set(t['other'] for t in tail))))
    save(OUT/'loudest.csv',candidates)
    file_stats = []
    for g,duration in live.items():
        real = [float(a['score']) for a in zero if int(a['file'])==g]
        acc = [float(a['score']) for a in bg if int(a['file'])==g]
        file_stats.append(dict(file=g,live=duration,n=len(real),n_shift=len(acc),
            max_real=max(real,default=''),max_shift=max(acc,default=''),
            real_hour=len(real)*3600/duration,shift_hour=len(acc)*3600/(45*duration)))
    save(OUT/'files.csv',file_stats)
    print('live, unshifted, shifts, counts above high cut',sum(live.values()),len(zero),len(bg),
          summary[0]['high'],sum(a['high'] for a in summary[1:]))
    print('shift maxima percentiles',np.percentile([s['maximum'] for s in summary[1:]],[0,25,50,75,100]))
    print('loudest',candidates[0])
    return summary[0]['high']


def bound(n):
    return chi2.ppf(.95,2*(n+1))/2


def rates(trials,live,n):
    days = sum(live.values())/86400
    weights = {g:t/sum(live.values())/COUNT for g,t in live.items()}
    eps = np.sqrt(.5*np.log(20)*COUNT*sum(x*x for x in weights.values()))
    mu = bound(n)
    groups = defaultdict(list)
    for t in trials:
        groups[t['kind'],float(t['hrss22'])].append(t)
    rows = []
    for kind in KINDS:
        for amp in LEVELS:
            group = groups[kind,amp]
            assert Counter(int(t['file']) for t in group)=={g:COUNT for g in live}
            w = np.array([weights[int(t['file'])] for t in group])
            hits = np.array([int(t['found']) for t in group])
            power = np.array([float(t['score']) for t in group])
            close = np.array([abs(float(t['error']))<=.05 for t in group])
            pre = np.array([int(t['pre']) for t in group],bool)
            assert np.array_equal(hits,(power>HIGH)&close&~pre)
            eff = float(hits@w)
            low = max(0.,eff-eps)
            rows.append(dict(kind=kind,hrss22=amp,trials=len(hits),recoveries=hits.sum(),
                efficiency=eff,lower95=low,days=days,real_high=n,mu95=mu,
                upper90_day=mu/(days*low) if low else np.inf,
                timing_loss=((power>HIGH)&~close).sum(),preexisting=pre.sum(),
                median_snr=np.median([float(t['snr']) for t in group]),
                above_floor=float(w@((power>FLOOR)&close&~pre))))
    save(OUT/'limits.csv',rows)
    for x in rows:
        print(x['kind'],x['hrss22'],x['recoveries'],round(x['efficiency'],4),round(x['upper90_day'],3))


if __name__ == '__main__':
    live = exposure()
    n = summarize(read(OUT/'noise.csv.gz'),live)
    rates(read(OUT/'injections.csv.gz'),live,n)
