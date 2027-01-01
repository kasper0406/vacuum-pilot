"""Exploratory power-law representation of the received clock sweeps.
The exponent uses exact duration, cycles and band edges. No detector data enter the fit.
"""
from study import *
from scipy.optimize import brentq
from overlaps import unit,weights,overlap


def scales(p,a,lo,hi):
    logband=np.log(hi/lo)
    integral=logband if p==1. else np.expm1((p-1)*logband/p)/(p-1)
    tau=a*logband/(lo*integral)
    return tau,-tau*np.expm1(-logband/p)


def exponent(duration,a,lo,hi):
    return brentq(lambda p:scales(p,a,lo,hi)[1]-duration,.10,10.)


def power_law(p,a,beta=0.,lo=35.,hi=350.,taper=.12):
    """Analytic approximation, seconds relative to upper crossing. Same output as family.wave."""
    tau,duration=scales(p,a,lo,hi)
    dt=(np.arange(d.N)-d.N)/d.FS+duration
    u=dt>=0
    z=np.log1p(-dt[u]/tau)
    f=lo*np.exp(-p*z)
    cycles=lo*tau*(-z if p==1. else np.expm1((1-p)*z)/(p-1))
    v=np.log(f/lo)/np.log(hi/lo)
    env=(f/100)**(-beta)*np.sin(.5*np.pi*np.clip(np.minimum(v,1-v)/taper,0,1))**2
    y=np.zeros(d.N)
    y[u]=env*np.cos(2*np.pi*cycles)
    return d.fft.rfft(y)/d.FS


def run():
    cs=profiles()
    w=weights()
    cases=[]
    for group,rows in [('bank',read(OUT/'templates.csv')),('injection',read(OUT/'overlaps.csv'))]:
        for i,j in enumerate(rows['profile']):
            s=rows['start'][i];a=rows['a'][i]
            beta,lo,hi,r=[rows[k][i] if k in rows else default for k,default in
                          zip(('beta','lower','upper','taper'),(0.,35.,350.,.12))]
            args=(a,beta,lo,hi,r)
            h,pars=wave(cs[int(j)],s,*args)
            dur=pars['duration']
            p=exponent(dur,a,lo,hi)
            analytic=power_law(p,*args)
            log=power_law(1.,*args)
            match=overlap(unit(h,w),unit(np.stack((log,analytic)),w))
            cases.append(dict(group=group,index=i,profile=int(j),start=s,a=a,beta=beta,
                        lower=lo,upper=hi,taper=r,duration=dur,p=p,log=match[0],power=match[1]))
    write(OUT/'surrogate.csv',cases)
    for k in ('p','log','power'):
        vals=[c[k] for c in cases if c['group']=='injection']
        print(k,np.percentile(vals,[0,5,50,95,100]),np.sum(np.array(vals)>=.97))
    print('bank exponents',[c['p'] for c in cases[:36:6]])


if __name__=='__main__':
    run()
