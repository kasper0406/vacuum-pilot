"""Generate example chirps in seconds with NumPy alone. No LIGO data, ODE solver or LAL required."""
from pathlib import Path
import math
import csv
import numpy as np


def sweep(t,p,a,low=35.,high=350.,beta=0.,taper=.12):
    """Return frequency and tapered real waveform, zero off band. t=0 at the lower crossing.
    Total cycles = a ln(high/low). p=1 gives a logarithmic phase.
    """
    t=np.asarray(t,dtype=float)
    if not (p>0 and a>0 and 0<low<high and 0<taper<=.5):
        raise ValueError('Check exponent, cycles, frequency order and taper.')
    band=math.log(high/low)
    integral=band if p==1. else math.expm1((p-1)*band/p)/(p-1)
    tau=a*band/(low*integral)
    duration=-tau*math.expm1(-band/p)
    active=(t>=0)&(t<=duration)
    freq=np.zeros_like(t);strain=np.zeros_like(t)
    z=np.log1p(-t[active]/tau)
    f=low*np.exp(-p*z)
    cycles=low*tau*(-z if p==1. else np.expm1((1-p)*z)/(p-1))
    v=np.log(f/low)/band
    env=(f/100)**(-beta)*np.sin(.5*np.pi*np.clip(np.minimum(v,1-v)/taper,0,1))**2
    freq[active]=f
    strain[active]=env*np.cos(2*np.pi*cycles)
    return freq,strain


def parameters():
    with (Path(__file__).parent/'results'/'surrogate.csv').open() as f:
        return [(float(r['p']),float(r['a'])) for r in csv.DictReader(f) if r['group']=='bank']


def bank(t):
    return np.stack([sweep(t,p,a)[1] for p,a in parameters()])


if __name__=='__main__':
    import sys
    t=np.arange(1024)/4096.
    h=bank(t)
    np.savetxt(sys.stdout,np.column_stack((t,h.T)),delimiter=',',fmt='%.12g',
               header='seconds,'+','.join(f'template_{i}' for i in range(len(h))),comments='')
