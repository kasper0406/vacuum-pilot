"""Finite-radius clock-transfer curves for held-out and bank geometries."""
from data import HERE,OUT,OLD
import csv
import numpy as np
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import brentq
import clocks as c
from clocks import sphere
import detector as d

TRAIN=(.007,.1,1.)
HOLD=(.015,.045,.22,.55)
ALL=TRAIN+HOLD
NODES=np.linspace(0,65,1301)


def generate(n,tol):
    p=sphere.primary(.030811633294444737,.01,n,tol=tol,end=30.)
    records=[]
    curves=[]
    for i,ratio in enumerate(ALL):
        rho=.1 if ratio in TRAIN else (.065 if i%2 else .135)
        n2=32 if n==128 else 20
        b,r=sphere.tune(p,ratio,rho=rho,n2=n2,dx=.1,tol=tol)
        sol,chi=c.dense_profile(p,dict(log_strength=b,rho=rho,n2=n2,dx=.1,tol=tol,
                                   kappa=p['kappa'],target=ratio,Y=r['Y'],chi=r['chi'])) if rho==.1 else replay(p,b,rho,n2,tol,r,ratio)
        trace=c.experiment(sol,chi,NODES)
        assert np.all(np.diff(trace[:,2])<0)
        curves.append(trace)
        records.append(dict(profile=i,role='bank' if i<3 else 'injection',n=n,rho=rho,
            ratio=ratio,achieved=chi/p['kappa'],Y=r['Y'],chi=chi,
            log_strength=b,max_G_over_q=max(abs(r['trace'][:,9]))))
        print(records[-1],flush=True)
    return records,np.array(curves)


def replay(p,b,rho,n2,tol,r,ratio):
    # Dense replay of the finite-width gas under a different second-band energy scale.
    from scipy.integrate import solve_ivp
    from unittest.mock import patch
    saved=[]
    def record(*args,**kw):
        ans=solve_ivp(*args,**kw,dense_output=True)
        saved.append(ans)
        return ans
    with patch.object(sphere,'solve_ivp',record):
        check=sphere.exterior(p,b,rho,n2,.1,tol,80+32/(p['kappa']*ratio))
    assert abs(r['chi']-check['chi'])<1e-8 and abs(r['Y']-check['Y'])<1e-8
    return saved[-1],check['chi']


def profiles():
    a=np.loadtxt(OUT/'clocks.csv',delimiter=',',skiprows=1).reshape(len(ALL),len(NODES),7)
    return [clock(x[:,1:]) for x in a]


def clock(trace):
    s=trace[:,0]
    time=trace[:,2]
    rate=trace[:,4]/time
    return (CubicHermiteSpline(s,time,-1/rate,extrapolate=False),
            CubicHermiteSpline(time[::-1],s[::-1],-rate[::-1],extrapolate=False))


def wave(curve,start,a,beta=0.,lower=35.,upper=350.,taper=.12,plain=False):
    """Match cycle count a log(f_max/f_min). Times and phases are chosen by hand."""
    time,label=curve
    span=np.log(upper/lower)
    finish=brentq(lambda p:time(start,1)/time(p,1)-upper/lower,start,65.)
    cycle_rate=a*span/(finish-start)
    scale=-cycle_rate/(lower*time(start,1))
    duration=(time(start)-time(finish))*scale
    t=(np.arange(d.N)-d.N)/d.FS
    if plain:
        duration=a*(1/lower-1/upper)
        keep=t>=-duration
        f=a/(a/upper-t[keep])
        phase=a*np.log(f/lower)
    else:
        keep=t>=-duration
        u=time(finish)-t[keep]/scale
        f=-cycle_rate*label(u,1)/scale
        phase=cycle_rate*(label(u)-start)
    x=np.log(f/lower)/span
    envelope=(f/100)**(-beta)*np.sin(.5*np.pi*np.clip(np.minimum(x,1-x)/taper,0,1))**2
    signal=np.zeros(d.N)
    signal[keep]=envelope*np.cos(2*np.pi*phase)
    assert np.isfinite(signal).all() and duration<1.6
    return d.fft.rfft(signal)/d.FS,dict(finish=finish,duration=duration,
                       source_cycles_per_s=cycle_rate,seconds_per_unit=scale)


def shapes(curves):
    transfer=[]; dense=[]; records=[]
    for i in range(3):
        for start in (2.,12.):
            for a in (1.75,2.5,3.5,5.,7.,9.5):
                s,p=wave(curves[i],start,a)
                transfer.append(s)
                records.append(dict(profile=i,start=start,a=a,**p))
    for a in np.geomspace(1.55,9.95,36):
        dense.append(wave(curves[0],2.,a,plain=True)[0])
    return np.array(transfer),np.array(dense),records


def write(name,rows):
    with (OUT/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)


if __name__=='__main__':
    coarse,a=generate(64,2e-12)
    fine,b=generate(128,1e-12)
    for i,row in enumerate(fine):
        row['time_change']=max(abs(a[i,:,2]/b[i,:,2]-1))
        row['gain_change']=max(abs(a[i,:,4]/b[i,:,4]-1))
        row['Y_change']=abs(row['Y']-coarse[i]['Y'])
    write('profiles.csv',fine)
    np.savetxt(OUT/'clocks.csv',np.column_stack((np.repeat(np.arange(len(ALL)),len(NODES)),b.reshape(-1,6))),
        header='profile,s,w,T,log10_ratio,gain,normalized',comments='',delimiter=',')
    fitted,control,rows=shapes(profiles())
    approx=shapes([clock(x) for x in a])[0]
    for j,row in enumerate(rows):
        row['fractional_wave_change']=np.linalg.norm(approx[j]-fitted[j])/np.linalg.norm(fitted[j])
    write('templates.csv',rows)
