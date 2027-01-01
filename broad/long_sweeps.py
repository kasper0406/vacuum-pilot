"""Exploratory paired sensitivity at matched accidental counts. No candidate search."""
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import sys
import time
import numpy as np
from inputs import RESULT
from forward import s,r,d,banks,save,read
from run_search import SAMPLE,part,masks
from phase_probe import PROBE,N,signals,STARTS,HEIGHTS

CAL = SAMPLE[1::4]
SETS = CAL+PROBE
SHIFTS = tuple(int(k) for k in s.SHIFTS if k)


@lru_cache(maxsize=1)
def longer():
    b = banks()[1]
    add = np.stack([r.power_law(p,a) for p in (1.,1.3,1.6,1.9)
                    for a in np.arange(10.25,18.01,.25)])
    return [*b[:2],np.concatenate([b[2],add]),*b[3:]]


def paired(g,x,blocks,b):
    for a in read(part('placements',g)):
        trial = int(a['trial'])
        if trial>=N:
            continue
        j = int(a['second'])-g
        i = j//64*64
        index = np.array([j-i-2])
        w = r.pool(blocks[i])
        noise = s.recenter(s.windows(x,i),index,index)
        sig,items = signals(a)
        use = [k for k,item in enumerate(items) if item['omega']==10.]
        z,q = s.score(np.concatenate([noise,noise+sig[use]]),w,b)
        for k,pos in enumerate(use,1):
            dt = z[k,r.INDEX['sample']]/d.RATE-float(a['epoch'])
            yield dict(file=g,trial=trial,profile=a['profile'],**items[pos],score=q[k],
                       pre=q[0],offset=dt,shape=int(z[k,r.INDEX['shape']]))


def worker(g):
    start = time.monotonic()
    b = longer()
    x,blocks,_ = masks(g)
    if g in PROBE and not part('long_inj',g).exists():
        save(part('long_inj',g),list(paired(g,x,blocks,b)))
    if not part('long_bg',g).exists():
        original = s.SHIFTS
        try:
            s.SHIFTS = np.asarray(SHIFTS)
            rows = []
            for i,ws in blocks.items():
                for a in s.triggers(s.windows(x,i),r.pool(ws),b,g,i):
                    assert a['shift']!=0
                    rows.append({k:a[k] for k in ('file','block','second','other','shift','score','shape')})
            save(part('long_bg',g),rows)
        finally:
            s.SHIFTS = original
    print(g,round(time.monotonic()-start,1),flush=True)


def run():
    with ProcessPoolExecutor(3) as pool:
        list(pool.map(worker,SETS))
    for key,files in [('long_bg',SETS),('long_inj',PROBE)]:
        save(RESULT/(key+'.csv.gz'),[a for g in files for a in read(part(key,g))])


def report():
    exposure = {int(a['file']):int(a['live']) for a in read(RESULT/'live.csv')}
    cal = sum(exposure[g] for g in CAL)*len(SHIFTS)/3600
    test = sum(exposure[g] for g in PROBE)*len(SHIFTS)/3600
    # Match the empirical count closest to one accidental second per hour.
    target = round(cal)
    summaries,eff,checks = [],[],[]
    for number,bg,inj in [(174,'passing','phase_trials'),(302,'long_bg','long_inj')]:
        noise = [a for a in read(RESULT/(bg+'.csv.gz')) if int(a['shift'])!=0]
        trials = [a for a in read(RESULT/(inj+'.csv.gz')) if float(a['omega'])==10.]
        c = sorted([float(a['score']) for a in noise if int(a['file']) in CAL],reverse=True)
        cut = (c[target-1]+c[target])/2.
        assert cut>s.FLOOR and sum(q>cut for q in c)==target
        n = 0
        for g in PROBE:
            vals = [a for a in noise if int(a['file'])==g]
            count = sum(float(a['score'])>cut for a in vals)
            n += count
            checks.append(dict(shapes=number,file=g,gt=count,hours=exposure[g]*len(SHIFTS)/3600))
        summaries.append(dict(shapes=number,cut=cut,cal_hours=cal,cal_n=target,cal_rate=target/cal,
                test_hours=test,test_n=n,test_rate=n/test))
        print(summaries[-1])
        for kind in ('clock','quadrupole'):
            for start in STARTS:
                for level in HEIGHTS:
                    sample = [a for a in trials if a['kind']==kind and float(a['start'])==start
                              and float(a['hrss22'])==level]
                    assert len(sample)==len(PROBE)*N
                    good = [a for a in sample if float(a['pre'])<=cut<float(a['score']) and abs(float(a['offset']))<=.05]
                    eff.append(dict(shapes=number,kind=kind,start=start,hrss22=level,n=len(sample),
                                    hits=len(good),fraction=len(good)/len(sample)))
                    if level==2.:
                        print(number,kind,start,len(good))
    save(RESULT/'long_rates.csv',summaries)
    save(RESULT/'long_files.csv',checks)
    save(RESULT/'long_recovery.csv',eff)


if __name__=='__main__':
    if '--run' in sys.argv:
        run()
    report()
