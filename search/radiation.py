"""Prescribed phase vs a rotating quadrupole. No Einstein-equation source is inferred."""
import lal
import numpy as np
from scipy import fft
from scipy.special import betainc
from survey import d, r, HIGH, score, windows, recenter
from surrogate import scales

KINDS = ('log','power','omega2','derivative')
LEVELS = np.array([.5,1.,2.,5.,10.])  # 1e-22 Hz^(-1/2), polarizations before projection
SITES = [lal.CachedDetectors[i] for i in (lal.LHO_4K_DETECTOR,lal.LLO_4K_DETECTOR)]
COUNT = 100
SEED = 390202702


def sweep(p,a,phase,taper,fs):
    """Samples ending just before the 350 Hz crossing, zero outside the sweep."""
    tau,duration = scales(p,a,35.,350.)
    t = np.arange(-int(fs*duration),0)/fs
    z = np.log1p(-(duration+t)/tau)
    f = 35*np.exp(-p*z)
    cycles = 35*tau*(-z if p==1. else np.expm1((1-p)*z)/(p-1))
    v = np.log10(f/35.)
    amp = betainc(6,6,np.clip(np.minimum(v,1-v)/taper,0,1))
    return f,amp*np.exp(1j*(phase+2*np.pi*cycles))


def raw(p,a,phase,cosi,taper=.24,fs=8192):
    """Fourier quadratures in the 8 s analysis buffer. Common C5 edge taper.
    Fourier differentiation applies to the whole moment, including its envelope.
    """
    assert fs >= 1024 and fs%1024==0
    f,q = sweep(p,a,phase,taper,fs)
    _,log = sweep(1.,a,phase,taper,fs)
    data = np.zeros((3,2,fs*d.T))
    for j,z in enumerate([log,q,-q*(f/100)**2]):
        data[j,0,-len(z):] = .5*(1+cosi**2)*z.real
        data[j,1,-len(z):] = cosi*z.imag
    h = fft.rfft(data)/fs
    freq = fft.rfftfreq(fs*d.T,1/fs)
    return np.concatenate([h,-h[1:2]*(freq/100)**2])


def rss2(h):
    """Sum squared plus and cross amplitudes in time, Parseval for an even grid."""
    return (2*np.sum(abs(h[...,1:-1])**2,axis=(-1,-2))+
            np.sum(abs(h[...,[0,-1]])**2,axis=(-1,-2)))/d.T


def polarizations(p,a,phase,cosi,taper=.24,fs=8192):
    h = raw(p,a,phase,cosi,taper,fs)
    original = rss2(h)
    # Define hrss for the actual injected wave below 512 Hz.
    z = h[:,:,:len(d.F)].copy()
    z[:,:,-1] = 0.
    energy = rss2(z)
    return z/np.sqrt(energy[:,None,None]), 1-energy/original


def antenna(when,ra,dec,psi):
    t = lal.LIGOTimeGPS(float(when))
    gmst = lal.GreenwichMeanSiderealTime(t)
    response = np.array([lal.ComputeDetAMResponse(det.response,ra,dec,psi,gmst)
                         for det in SITES])
    delays = np.array([lal.TimeDelayFromEarthCenter(det.location,ra,dec,t) for det in SITES])
    return response,delays[1]-delays[0]


def draw(rng,second,epoch):
    ra = rng.uniform(0,2*np.pi)
    dec = np.arcsin(rng.uniform(-1,1))
    psi = rng.uniform(0,np.pi)
    phase = rng.uniform(0,2*np.pi)
    cosi = rng.uniform(-1,1)
    p = rng.uniform(1.41,1.90)
    a = rng.uniform(3,10)
    h,lost = polarizations(p,a,phase,cosi)
    resp,lag = antenna(second+epoch,ra,dec,psi)
    delta = (3+epoch+np.array([0.,lag]))[:,None]
    # Data convention is 1e21 times physical strain. Return at hrss = 1e-22.
    v = .1*(resp@h)*np.exp(-2j*np.pi*d.F*delta)
    meta = dict(ra=ra,dec=dec,psi=psi,phase=phase,cosi=cosi,a=a,p=p,
                lag=lag,epoch=epoch,Hplus=resp[0,0],Hcross=resp[0,1],
                Lplus=resp[1,0],Lcross=resp[1,1])
    return v,meta,lost


def trials(gps,x,blocks,b,noise):
    veto = {int(row['second']) for row in noise if int(row['shift'])==0 and float(row['score'])>HIGH}
    # Independent random streams keyed to each file, placement shared across families.
    rng = np.random.default_rng([SEED,gps])
    jobs = {}
    for trial in range(COUNT):
        pos = rng.uniform(0,len(blocks)*60)
        block = list(blocks)[int(pos)//60]
        jobs.setdefault(block,[]).append((trial,int(pos)%60,pos-int(pos)))
    rows = []
    for block,draws in jobs.items():
        w = r.pool(blocks[block])
        buf = windows(x,block)
        for trial,sec,epoch in draws:
            second = gps+block+2+sec
            tile = recenter(buf,np.array([sec]),np.array([sec]))
            v,meta,lost = draw(rng,second,epoch)
            injected = (v[:,None]*LEVELS[None,:,None,None]).reshape(-1,2,len(d.F))
            snr = np.sqrt(np.sum(w*abs(injected)**2,axis=(1,2)))
            z,scores = score(tile+injected,w,b)
            for k,value in enumerate(scores):
                j,l = divmod(k,len(LEVELS))
                err = z[k,r.INDEX['sample']]/d.RATE-epoch
                rows.append(dict(file=gps,trial=trial,second=second,kind=KINDS[j],
                    hrss22=LEVELS[l],score=value,error=err,snr=snr[k],
                    pre=int(second in veto),found=int(second not in veto and value>HIGH and abs(err)<=.05),
                    tail=lost[j],shape=int(z[k,r.INDEX['shape']]),**meta))
    return rows
