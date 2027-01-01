"""Clock transfer from the flat center to a fixed-area sphere. Units set by r_obs=1."""
import csv
from pathlib import Path
import sys
import numpy as np
from unittest.mock import patch
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE=Path(__file__).resolve().parent
OLD=HERE.parent/'followup'
OUT=HERE/'results'
sys.path.insert(0,str(OLD))
import sphere
from rosen import beam


def dense_profile(primary,row):
    """Repeat an archived shot, saving the integrator's high-order interpolant."""
    saved=[]
    def record(*args,**kw):
        sol=solve_ivp(*args,**kw,dense_output=True)
        saved.append(sol)
        return sol
    with patch.object(sphere,'solve_ivp',record):
        r=sphere.exterior(primary,row['log_strength'],rho=.1,n2=int(row['n2']),
             dx=row['dx'],tol=row['tol'],end=80+32/(row['kappa']*row['target']))
    if abs(r['chi']-row['chi'])>1e-8 or abs(r['Y']-row['Y'])>1e-8:
        raise ValueError('Horizon changed in replay')
    return saved[-1],r['chi']


def fields(solution,w):
    z=solution.sol(w)
    q=np.exp(z[1])
    p=z[2]*q
    if not ((p>0)&(p<1)).all():
        raise ValueError('Receiver left the timelike region')
    # s = -log R on the worldline, ds/dw = 1-P.
    s=w-z[3]
    speed=np.sqrt(2*q*p*(1-p))               # d tau_receiver/dw
    return s,speed,(1-p)/speed               # ds/d tau_receiver


def remaining(sol,chi,w,order):
    """Integrate back from the outer end, retaining the positive exponential tail."""
    edges=np.unique(np.r_[w,sol.t])
    dx=np.diff(edges)/2
    node,weight=np.polynomial.legendre.leggauss(order)
    evals=edges[:-1,None]+dx[:,None]*(1+node)
    _,speed,_=fields(sol,evals.ravel())
    integral=dx*(speed.reshape(-1,order)@weight)
    tail=fields(sol,edges[-1])[1]/chi
    return np.r_[np.cumsum(integral[::-1])[::-1]+tail,tail][np.searchsorted(edges,w)]


def experiment(sol,chi,s):
    w=np.array([brentq(lambda t:fields(sol,t)[0]-x,0.,sol.t[-1],xtol=1e-13) for x in s])
    actual,rate,f=fields(sol,w)
    np.testing.assert_allclose(actual,s,atol=2e-11,rtol=1e-12)
    tau=remaining(sol,chi,w,16)
    np.testing.assert_allclose(tau,remaining(sol,chi,w,8),rtol=5e-9,atol=1e-32)
    # Use logs for very small clock ratios. Do not exponentiate at late times.
    return np.c_[s,w,tau,(np.log(f)-s)/np.log(10),tau*f,tau*f*chi]


def widths():
    rows=[]
    for n in (8,32,128,512):
        data,_=beam(n)
        u=data[:,0]
        for width in (.005,.05,.2):
            step=round(width/(u[1]-u[0]))
            # Compare two finite-difference opening speeds over identical windows.
            err=data[:,1]-data[:,3]
            speed=(err[step:]-err[:-step])/width
            center=(u[step:]+u[:-step])/2
            mask=(center>=.4)&(center<=1.6)
            inst=(data[:,4]-data[:,6])[(u>=.4)&(u<=1.6)]
            rms=lambda v:np.sqrt(np.mean(v*v))
            rows.append([n,width,rms(speed[mask]),rms(inst)])
    np.savetxt(OUT/'resolution.csv',rows,delimiter=',',comments='',
               header='N,window,rms_difference_of_secants,rms_instantaneous_error')


def main():
    rows=np.genfromtxt(OLD/'results/horizons.csv',delimiter=',',names=True)
    records={}
    labels={1.:'matched',.007:'asymmetric'}
    a=np.genfromtxt(OLD/'results/primary_refinement.csv',delimiter=',',names=True)['a'][0]
    for n in (128,256):
        group=rows[(rows['n']==n)&(rows['dx']==.1)&(rows['tol']<=1.e-12)]
        first=group[0]
        primary=sphere.primary(a,.01,n,tol=first['tol'],end=first['end'])
        c=primary['R']*np.sqrt(primary['l']/2)
        print(n,'frequency ratio at inner horizon',c,flush=True)
        for row in group:
            name=labels[row['target']]
            sol,chi=dense_profile(primary,row)
            # Sample same source clocks on both refinements, s=0 to 20 e-folds
            # in the asymptotic tail. Dense in the common finite range.
            ref=.10584554*row['target']
            s=np.unique(np.r_[np.linspace(0,40,401),np.geomspace(40,20/ref,150),
                              np.log(10)*np.array([1,2,3,4,8,12,20]),[5/ref,10/ref,15/ref,20/ref]])
            output=experiment(sol,chi,s)
            records[name,n]=output
            print(name,chi,'asymptotic gain',1/chi,flush=True)
            print(output[[0,np.argmin(abs(s-np.log(10))),np.argmin(abs(s-np.log(1000))),-1]])
            np.savetxt(OUT/f'clock_{name}_{n}.csv',output,delimiter=',',comments='',
              header='s,w,remaining_receiver,log10_frequency_ratio,log_phase_gain,normalized_gain')
    for name in labels.values():
        a,b=records[name,128],records[name,256]
        ix=a[:,0]<=40
        print(name,'max relative change (tau, gain) to s=40 and at final point',
             np.max(abs(a[ix][:,[2,4]]/b[ix][:,[2,4]]-1),axis=0),abs(a[-1,[2,4]]/b[-1,[2,4]]-1))
    widths()


if __name__=='__main__':
    main()
