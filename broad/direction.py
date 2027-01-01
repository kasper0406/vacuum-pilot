"""Descriptive comparison of the same sweep shapes in both time directions."""
import time
import sys
from concurrent.futures import ProcessPoolExecutor
from collections import defaultdict
import numpy as np
from run_search import SAMPLE,WORK,part,masks
from inputs import RESULT
from forward import s,r,d,banks,save,read,draw,rad,KINDS,models

AMP = 2.


def harmonic(x,w,templates):
    # All times in [2,5) of the recentered 8 s tile. Identical ranges in both directions.
    best = np.zeros(len(x))
    for k in range(0,len(templates),48):
        h,l = r.pairpow(r.prior.powers(x,w,templates[k:k+48],2,5))
        response = np.minimum(r.MAXR*np.minimum(h,l),2*h*l/np.maximum(h+l,1.e-25))
        best = np.maximum(best,response.max((1,2)))
    return best


def direction(x,w,b):
    shapes = np.concatenate([b[0],b[2]])
    return harmonic(x,w,shapes),harmonic(x,w,shapes.conj())


def replay(row):
    args = {k:float(row[k]) for k in ['start','a','phase','cosi','lo','hi','taper','slope','spacing','pulsephase']}
    coords = [float(row[k]) for k in ('ra','dec','psi')]
    sec,epoch = int(row['second']),float(row['epoch'])
    h,_ = models(int(row['profile']),**args)
    resp,lag = rad.antenna(sec+epoch,*coords)
    arrivals = (3+epoch+np.array([0.,lag]))[:,None]
    return AMP*.1*(resp@h)*np.exp(-2j*np.pi*d.F*arrivals)


def run_file(g):
    t = time.monotonic()
    x,blocks,_ = masks(g)
    groups = defaultdict(list)
    for a in read(part('placements',g)):
        i = (int(a['second'])-g)//64*64
        groups[i].append(a)
    results = []
    b = banks()[1]
    scored = {(int(a['trial']),a['kind']):a for a in read(part('injections',g)) if float(a['hrss22'])==AMP}
    for i,group in groups.items():
        w = r.pool(blocks[i])
        buf = s.windows(x,i)
        for a in group:
            ix = np.array([int(a['second'])-g-i-2])
            tile = s.recenter(buf,ix,ix)
            strain = replay(a)
            f,rev = direction(tile+strain,w,b)
            for k,kind in enumerate(KINDS):
                z = scored[int(a['trial']),kind]
                snr = np.sqrt((w*abs(strain[k])**2).sum())
                assert np.isclose(snr,float(z['snr']),rtol=1.e-11)
                assert f[k]+.005>=float(z['score'])
                results.append(dict(file=g,trial=a['trial'],kind=kind,hrss22=AMP,
                        overlap=z['recovered'],timed=z['timed'],forward=f[k],reverse=rev[k]))
    save(part('direction',g),results)
    print(g,round(time.monotonic()-t,1),flush=True)


def run():
    pending = [g for g in SAMPLE if not part('direction',g).exists()]
    active = {}
    with ProcessPoolExecutor(1) as pool:
        while pending or active:
            for g in list(active):
                if active[g].done():
                    active.pop(g).result()
            for g in list(pending):
                if active:
                    break
                if part('injections',g).exists():
                    active[g] = pool.submit(run_file,g)
                    pending.remove(g)
            if pending and not active and '--wait' not in sys.argv:
                raise RuntimeError('Run the primary search first')
            if pending or active:
                time.sleep(2)
    save(RESULT/'direction.csv.gz',[a for g in SAMPLE for a in read(part('direction',g))])


if __name__=='__main__':
    run()
