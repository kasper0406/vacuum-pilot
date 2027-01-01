"""Exploratory search for long sweeps, separate from the primary and replication."""
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import sys
import time
from inputs import RESULT
from forward import s,r,d,read,save
from long_sweeps import longer,CAL,PROBE
from run_search import SAMPLE,part,masks
from tables import ordered,timing

HOLD = [g for g in SAMPLE if g not in CAL+PROBE]
EXTRA = 210  # 30 logs, 36 size controls skipped by the statistic, 144 other shapes
GRID = [(p,a) for p in (1.,1.3,1.6,1.9) for a in np.arange(10.25,18.01,.25)]


def worker(g):
    if part('long_scan',g).exists():
        return
    start = time.monotonic()
    x,blocks,info = masks(g)
    expected = next(a for a in read(RESULT/'live.csv') if int(a['file'])==g)
    assert info['blocks']==expected['blocks']
    b = longer()
    rows = []
    for i,ws in blocks.items():
        rows.extend(s.triggers(s.windows(x,i),r.pool(ws),b,g,i))
    save(part('long_scan',g),rows)
    print(g,round(time.monotonic()-start,1),flush=True)


def run():
    assert len(HOLD)==24
    with ProcessPoolExecutor(4) as pool:
        list(pool.map(worker,HOLD))
    save(RESULT/'long_scan.csv.gz',[a for g in HOLD for a in read(part('long_scan',g))])


def summarize():
    rows = read(RESULT/'long_scan.csv.gz')
    seconds = sum(int(t['live']) for t in read(RESULT/'live.csv') if int(t['file']) in HOLD)
    stats = []
    for k in s.SHIFTS:
        group = ordered([a for a in rows if int(a['shift'])==k])
        extra = [a for a in group if int(float(a['shape']))>=EXTRA]
        h,l = timing(group[0])
        entry = dict(shift=k,seconds=seconds,n=len(group),maximum=float(group[0]['score']),H=h,L=l,
                     long_n=len(extra),long_max=0.,long_H='',long_L='',p='',a='')
        if extra:
            t,u = timing(extra[0])
            p,a = GRID[int(float(extra[0]['shape']))-EXTRA]
            entry.update(long_max=float(extra[0]['score']),long_H=t,long_L=u,p=p,a=a)
        stats.append(entry)
    save(RESULT/'long_maxima.csv',stats)
    print(stats[0])
    for key in ('maximum','long_max'):
        print(key,'equal or louder',sum(a[key]>=stats[0][key] for a in stats[1:]),'out of 45')


if __name__=='__main__':
    if '--run' in sys.argv:
        run()
    summarize()
