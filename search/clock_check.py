"""Does the analytic phase fit survive differentiation of a prescribed moment?"""
import numpy as np
from scipy import fft
from scipy.optimize import brentq
from scipy.special import betainc
from survey import r,d,save,OUT
from radiation import polarizations
from surrogate import exponent
from overlaps import weights,unit,overlap


def clock_signals(curve,start,a,phase,taper=.24,fs=8192):
    # Same transfer law as robust/family.py, with the C5 taper and higher sample rate.
    time,label = curve
    finish = brentq(lambda p:time(start,1)/time(p,1)-10.,start,65.)
    rate = a*np.log(10)/(finish-start)
    scale = -rate/(35*time(start,1))
    duration = (time(start)-time(finish))*scale
    t = np.arange(-int(fs*duration),0)/fs
    u = time(finish)-t/scale
    freq = -rate*label(u,1)/scale
    cycles = rate*(label(u)-start)
    x = np.log10(freq/35.)
    amp = betainc(6,6,np.clip(np.minimum(x,1-x)/taper,0,1))
    moment = np.zeros(fs*d.T)
    moment[-len(t):] = amp*np.cos(phase+2*np.pi*cycles)
    straight = fft.rfft(moment)[:len(d.F)]/fs
    return np.stack((straight,-straight*(d.F/100)**2)),duration


def compare():
    gen = np.random.default_rng(390202703)
    curves = r.profiles()
    w = weights()
    b = r.banks()
    templates = unit(np.concatenate([b[0],b[2]]),w)
    rows = []
    for i in range(128):
        j = 3+i%4
        start,a,phase = gen.uniform([1.5,3.,0.],[13.,10.,2*np.pi])
        clock,duration = clock_signals(curves[j],start,a,phase)
        p = exponent(duration,a,35,350)
        z,lost = polarizations(p,a,phase,0.)
        ref = unit(z[:,0],w)
        precise = unit(polarizations(p,a,phase,0.,fs=16384)[0][:,0],w)
        other = unit(polarizations(p,a,phase,0.,taper=.36)[0][:,0],w)
        test = unit(clock,w)
        match = overlap(test,ref[[1,3]])
        bank = overlap(test[:,None],templates[None]).max(axis=1)
        rows.append(dict(profile=j,start=start,a=a,phase=phase,p=p,duration=duration,
            direct_fit=match[0],derivative_fit=match[1],direct_bank=bank[0],derivative_bank=bank[1],
            direct_to_derivative=overlap(ref[1],ref[3]),omega_to_derivative=overlap(ref[2],ref[3]),
            derivative_convergence=np.linalg.norm(ref[3]-precise[3]),
            derivative_taper=overlap(ref[3],other[3]),out_of_band=lost[3]))
    save(OUT/'clock_comparison.csv',rows)
    for k in list(rows[0])[4:]:
        print(k,np.percentile([float(a[k]) for a in rows],[0,5,50,95,100]))


if __name__ == '__main__':
    compare()
