"""Secondary comparison on time-shifted background and injections only."""
import sys
import time
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy import fft
import survey as s
from survey import d,r,WORK,OUT,DATES,save,read,FLOOR
from radiation import sweep,trials,COUNT,KINDS,LEVELS
from analysis import exposure


@lru_cache(maxsize=1)
def banks():
    b = r.banks()
    shapes = []
    for p in (1.,1.3,1.6,1.9):
        for a in np.geomspace(1.5,10,18):
            _,q = sweep(p,a,0.,.24,8192)
            v = np.zeros(8192*d.T)
            v[-len(q):] = q.real
            shapes.append(-(d.F/100)**2*fft.rfft(v)[:len(d.F)]/8192)
    return b,[*b[:2],np.concatenate([b[2],shapes]),*b[3:]]


def binaries(g,x,blocks,base,new,placements):
    rng = np.random.default_rng([390202704,g])
    output = []
    for i,ws in blocks.items():
        seconds = [(int(t['second'])-g-i-2,int(t['trial'])) for t in placements
                   if t['kind']=='log' and float(t['hrss22'])==1 and (int(t['second'])-g)//64*64==i]
        if not seconds:
            continue
        w = r.pool(ws)
        buf = s.windows(x,i)
        ys = []
        params = []
        for j,trial in seconds:
            h = np.array([j])
            y = s.recenter(buf,h,h)[0]
            for k,lo,hi in [('light',[35,.5,-.3],[100,1.,.3]),('heavy',[105,.25,-.6],[260,1.,.6])]:
                m,q,spin = rng.uniform(lo,hi)
                waveform = d.binary(m,q,spin,True)
                snr = rng.choice([8,12,20])
                lag = rng.uniform(-.0095,.0095)
                ratio = np.exp(rng.uniform(-.7,.7))
                phase = rng.uniform(0,2*np.pi,(2,1))
                times = rng.uniform(3.35,3.65)+np.array([0,lag])[:,None]
                v = waveform*np.array([1,ratio])[:,None]*np.exp(1j*phase-2j*np.pi*d.F*times)
                ys.append(y+v*snr/np.sqrt((w*abs(v)**2).sum()))
                params.append(dict(file=g,trial=trial,second=g+i+2+j,kind=k,snr=snr,mass=m,
                                   ratio=q,spin=spin,lag=lag,relative=ratio))
        old = s.score(np.stack(ys),w,base)[1]
        extra = s.score(np.stack(ys),w,new)[1]
        for meta,a,b in zip(params,old,extra):
            output.append(dict(**meta,base=a,extra=b))
    assert len(output)==2*COUNT
    return output


def job(g):
    start = time.monotonic()
    base,new = banks()
    x,blocks,_ = s.masks(g)
    orig = read(WORK/f'noise-{g}.csv.gz')
    # Remove zero lag in this worker before any background ranking.
    s.SHIFTS = np.arange(8,53)
    bg = []
    for i,ws in blocks.items():
        for a in s.triggers(s.windows(x,i),r.pool(ws),new,g,i):
            assert a['shift']!=0
            bg.append({k:a[k] for k in ('file','second','other','shift','score','shape')})
    save(WORK/f'shifted-{g}.csv.gz',bg)
    injected = trials(g,x,blocks,new,orig)
    keep = ('file','trial','second','kind','hrss22','score','error','shape','snr','pre')
    save(WORK/f'extended-{g}.csv.gz',[{k:t[k] for k in keep} for t in injected])
    save(WORK/f'binaries-{g}.csv.gz',binaries(g,x,blocks,base,new,injected))
    print(g,round(time.monotonic()-start,1),'seconds',flush=True)


def run():
    s.check_aux()
    pending = [g for g in DATES if not (WORK/f'binaries-{g}.csv.gz').exists()]
    active = {}
    with ProcessPoolExecutor(2) as pool:
        while pending or active:
            for g in list(active):
                if active[g].done():
                    active.pop(g).result()
            for g in list(pending):
                if len(active)==2:
                    break
                if (WORK/f'noise-{g}.csv.gz').exists():
                    active[g] = pool.submit(job,g)
                    pending.remove(g)
            if pending and not active and '--wait' not in sys.argv:
                raise RuntimeError('Missing primary noise results')
            if pending or active:
                time.sleep(2)
    for k in ['shifted','extended','binaries']:
        s.collect(k)


def thresholds(bg,exposure_hours):
    values = [np.sort([float(a['score']) for a in group if int(a['shift'])!=0])[::-1] for group in bg]
    n = min(int(exposure_hours*3),*map(len,values))
    while n:
        cuts = [v[n] if n<len(v) else FLOOR for v in values]
        if all(sum(v>t)==n for v,t in zip(values,cuts)):
            return n,cuts
        n -= 1
    raise ValueError('No common count')


def report():
    live = exposure()
    total = sum(live.values())
    hours = total*45/3600
    n,cuts = thresholds([read(OUT/f'{tag}.csv.gz') for tag in ('noise','shifted')],hours)
    print('matched shifted seconds, per hour, cuts',n,n/hours,cuts)
    groups = {}
    orig,ext = [read(OUT/f'{tag}.csv.gz') for tag in ('injections','extended')]
    for a,b in zip(orig,ext,strict=True):
        assert all(a[k]==b[k] for k in ('file','trial','second','kind','hrss22','pre','snr'))
        flags = [float(t['score'])>c and abs(float(t['error']))<=.05 and not int(t['pre'])
                 for t,c in zip((a,b),cuts)]
        groups.setdefault((a['kind'],a['hrss22']),[]).append((int(a['file']),*flags))
    for t in read(OUT/'binaries.csv.gz'):
        flags = [float(t[k])>c for k,c in zip(('base','extra'),cuts)]
        groups.setdefault((t['kind'],''),[]).append((int(t['file']),*flags))
    rows = []
    for (kind,level),data in groups.items():
        g,a,b = zip(*data)
        assert len(data)==len(DATES)*COUNT
        w = np.array([live[i]/total/COUNT for i in g])
        a,b = np.array(a),np.array(b)
        row = dict(kind=kind,hrss22=level,shift_count=n,shift_rate=n/hours,base_cut=cuts[0],
                   extra_cut=cuts[1],trials=len(a),base_count=a.sum(),extra_count=b.sum(),
                   gains=(~a&b).sum(),losses=(a&~b).sum(),base=w@a,extra=w@b,delta=w@b-w@a)
        rows.append(row)
        print(kind,level,round(row['base'],4),round(row['extra'],4),row['gains'],row['losses'])
    save(OUT/'challenge.csv',rows)


if __name__ == '__main__':
    if '--run' in sys.argv:
        run()
    else:
        report()
