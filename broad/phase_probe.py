"""Exploratory source-clock frequencies, without forcing a chosen number of received cycles.
No new ranking or rate bound. This uses only injected signals on the selected strain.
"""
import json
import sys
import time
from functools import lru_cache
import numpy as np
from scipy.optimize import brentq
from inputs import HERE,RESULT
from run_search import SAMPLE,part,masks
from forward import s,d,r,rad,banks,profiles,models,read,save,CUT
from direction import direction

PROBE = SAMPLE[::4]
OMEGA = (1.,10.)
STARTS = (1.5,6.,13.)
HEIGHTS = (1.,2.)
N = 16


@lru_cache(maxsize=None)
def coefficient(profile,start,omega):
    t,_ = profiles()[profile]
    finish = brentq(lambda z:t(start,1)/t(z,1)-10,start,65.)
    cycles = omega*(finish-start)/(2*np.pi)
    # The generator uses rate=a*ln(hi/lo)/(finish-start). Fix it in emission time.
    return cycles/np.log(10.),cycles


def signals(a):
    sec,epoch = int(a['second']),float(a['epoch'])
    j = int(a['profile'])
    resp,lag = rad.antenna(sec+epoch,*[float(a[k]) for k in ('ra','dec','psi')])
    phase = np.exp(-2j*np.pi*d.F*(3+epoch+np.array([0.,lag]))[:,None])
    result = []
    fields = []
    for omega in OMEGA:
        for start in STARTS:
            p,cycles = coefficient(j,start,omega)
            y,dur = models(j,start,p,float(a['phase']),float(a['cosi']),35.,350.,.24,0.,3.,0.)
            assert dur<.8
            for k,kind in enumerate(('clock','quadrupole')):
                for level in HEIGHTS:
                    result.append(level*.1*(resp@y[k])*phase)
                    fields.append(dict(omega=omega,start=start,kind=kind,hrss22=level,a=p,
                            cycles=cycles,duration=dur))
    return np.stack(result),fields


def one(g):
    x,blocks,_ = masks(g)
    b = banks()[1]
    result = []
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
        z,q = s.score(np.concatenate([noise,noise+sig]),w,b)
        f,rev = direction(noise+sig,w,b)
        for k,entry in enumerate(items):
            dt = z[k+1,r.INDEX['sample']]/d.RATE-float(a['epoch'])
            hit = q[0]<=CUT and q[k+1]>CUT and abs(dt)<=.05
            result.append(dict(file=g,trial=trial,profile=a['profile'],**entry,score=q[k+1],
                            pre=q[0],offset=dt,forward=f[k],reverse=rev[k],hit=int(hit),
                            rising=int(hit and f[k]>rev[k])))
    save(part('phase',g),result)
    print(g,len(result),flush=True)


def summarize():
    rows = read(RESULT/'phase_trials.csv.gz')
    summary = []
    for omega in OMEGA:
        for start in STARTS:
            for k in ('clock','quadrupole'):
                for level in HEIGHTS:
                    sample = [a for a in rows if float(a['omega'])==omega and float(a['start'])==start
                              and a['kind']==k and float(a['hrss22'])==level]
                    assert len(sample)==len(PROBE)*N
                    cycles = [float(a['cycles']) for a in sample]
                    summary.append(dict(omega=omega,start=start,kind=k,hrss22=level,
                        cycles_min=min(cycles),cycles_max=max(cycles),
                        n=len(sample),hits=sum(int(a['hit']) for a in sample),
                        rising=sum(int(a['rising']) for a in sample)))
    save(RESULT/'phase.csv',summary)
    for a in summary:
        if a['hrss22']==2:
            print(a['omega'],a['start'],a['kind'],round(a['cycles_min'],2),
                  round(a['cycles_max'],2),a['hits'],a['rising'])


if __name__=='__main__':
    if '--run' in sys.argv:
        for g in PROBE:
            if '--wait' in sys.argv:
                while not part('injections',g).exists():
                    time.sleep(3)
            if not part('phase',g).exists():
                one(g)
        save(RESULT/'phase_trials.csv.gz',[a for g in PROBE for a in read(part('phase',g))])
    summarize()
