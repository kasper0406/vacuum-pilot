"""Inject sweeps from numerical clocks, with varied envelopes and reversed controls."""
from collections import defaultdict
from functools import lru_cache
import sys
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy import fft
from scipy.optimize import brentq
from scipy.special import betainc
from inputs import HERE,RESULT

sys.path.insert(0,str(HERE.parent/'search'))
import survey as s
import radiation as rad
from challenge import banks
from survey import d,r,save,read
from analysis import bound

KINDS = ('clock','quadrupole','pulsed','reverse_clock','reverse_quadrupole')
STRENGTH = (.5,1.,2.,5.)
CUT = 25.
GATE_DATES = s.DATES[::4]
FS = 8192
SEED = 390202711


@lru_cache(maxsize=1)
def profiles():
    return r.profiles()


def models(profile,start,a,phase,cosi,lo,hi,taper,slope,spacing,pulsephase,fs=FS):
    time_curve,inverse = profiles()[profile]
    finish = brentq(lambda z:time_curve(start,1)/time_curve(z,1)-hi/lo,start,65.)
    rate = a*np.log(hi/lo)/(finish-start)
    scale = -rate/(lo*time_curve(start,1))
    duration = (time_curve(start)-time_curve(finish))*scale
    t = np.arange(-int(fs*duration),0)/fs
    remaining = time_curve(finish)-t/scale
    f = -rate*inverse(remaining,1)/scale
    cycles = rate*(inverse(remaining)-start)
    x = np.log(f/lo)/np.log(hi/lo)
    w = betainc(6,6,np.clip(np.minimum(x,1-x)/taper,0,1))
    q = w*(f/100)**(-slope)*np.exp(1j*(2*np.pi*cycles+phase))
    pulses = np.exp(5*(np.cos(2*np.pi*cycles/spacing+pulsephase)-1))
    # Equal nominal support, including reversal about the support midpoint.
    out = np.zeros((3,2,fs*d.T))
    for j,z in enumerate([q,q*pulses,q[::-1]]):
        out[j,0,-len(t):] = .5*(1+cosi**2)*z.real
        out[j,1,-len(t):] = cosi*z.imag
    h = fft.rfft(out)[:,:,:len(d.F)]/fs
    h[:,:,-1] = 0.
    z = np.stack([h[0],-h[0]*(d.F/100)**2,h[1],h[2],-h[2]*(d.F/100)**2])
    return z/np.sqrt(rad.rss2(z)[:,None,None]),duration


def draw(rng,sec,epoch):
    v = dict(profile=int(rng.integers(3,7)),start=rng.uniform(1.5,13.),a=rng.uniform(2,11),
             phase=rng.uniform(0,2*np.pi),cosi=rng.uniform(-1,1),lo=rng.uniform(32,45),
             hi=rng.uniform(275,390),taper=rng.uniform(.18,.4),slope=rng.uniform(-.5,.5),
             spacing=rng.uniform(2,5),pulsephase=rng.uniform(0,2*np.pi))
    h,duration = models(**v)
    assert duration<.8 and np.isfinite(h).all()
    coords = dict(ra=rng.uniform(0,2*np.pi),dec=np.arcsin(rng.uniform(-1,1)),psi=rng.uniform(0,np.pi))
    antenna,lag = rad.antenna(sec+epoch,**coords)
    arrivals = (3+epoch+np.array([0.,lag]))[:,None]
    return .1*(antenna@h)*np.exp(-2j*np.pi*d.F*arrivals),dict(**v,**coords,lag=lag,epoch=epoch,duration=duration)


def trials(g,x,blocks,number,seed,bank):
    # Uniform over every second, including boundaries. Identical noise across all choices.
    rng = np.random.default_rng([seed,g])
    jobs = defaultdict(list)
    for trial in range(number):
        t = rng.uniform(0,len(blocks)*60)
        jobs[list(blocks)[int(t)//60]].append((trial,int(t)%60,t-int(t)))
    pars,output = [],[]
    for block,plans in jobs.items():
        w = r.pool(blocks[block])
        data = s.windows(x,block)
        for trial,j,epoch in plans:
            ix = np.array([j])
            tile = s.recenter(data,ix,ix)
            second = g+block+2+j
            y,meta = draw(rng,second,epoch)
            pars.append(dict(file=g,trial=trial,second=second,**meta))
            strain = (y[:,None]*np.array(STRENGTH)[None,:,None,None]).reshape(-1,2,len(d.F))
            snr = np.sqrt(np.sum(w*abs(strain)**2,axis=(1,2)))
            z,score = s.score(np.concatenate([tile,tile+strain]),w,bank)
            for k,value in enumerate(score[1:]):
                a,b = divmod(k,len(STRENGTH))
                peak = z[k+1,r.INDEX['sample']]/d.RATE
                # A cut on peak timing is for the upper limit only. Use the same
                # one-second and support-overlap rule for both time directions.
                same = epoch-meta['duration']-.05<=peak<=epoch+.05
                output.append(dict(file=g,trial=trial,kind=KINDS[a],hrss22=STRENGTH[b],
                    snr=snr[k],score=value,pre=score[0],offset=peak-epoch,overlap=int(same),
                    recovered=int(score[0]<=CUT and value>CUT and same),
                    timed=int(score[0]<=CUT and value>CUT and abs(peak-epoch)<=.05)))
    return pars,output


def preflight(g):
    x,blocks,_ = s.masks(g)
    return trials(g,x,blocks,48,SEED,banks()[1])


def gate():
    with ProcessPoolExecutor(2) as pool:
        out = list(pool.map(preflight,GATE_DATES))
    save(RESULT/'pilot_placements.csv',[a for pars,_ in out for a in pars])
    rows = [a for _,tr in out for a in tr]
    save(RESULT/'pilot_scores.csv.gz',rows)
    summary = []
    for kind in KINDS:
        for amp in STRENGTH:
            group = [a for a in rows if a['kind']==kind and a['hrss22']==amp]
            summary.append(dict(kind=kind,hrss22=amp,n=len(group),
                overlap=sum(a['recovered'] for a in group),timed=sum(a['timed'] for a in group)))
            print(summary[-1])
    save(RESULT/'pilot.csv',summary)


if __name__=='__main__':
    gate()
