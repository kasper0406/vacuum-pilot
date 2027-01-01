"""Diagnostic injection study. Only the pulse timing comes from the spherical metric."""
import json
from scipy.interpolate import CubicHermiteSpline, PchipInterpolator
from scipy.optimize import brentq
import scoring as s
from scoring import d,np,OUT
from fresh import FRESH


def phase(name,start,n=256):
    z=np.genfromtxt(OUT/f'clock_{name}_{n}.csv',delimiter=',',names=True)
    use=z['s']<=40.
    stamp=z['s'][use]
    time=z['remaining_receiver'][use]
    rate=z['log_phase_gain'][use]/time
    # Invert the remaining-receiver-time curve, whose slope is -1/f.
    tau=CubicHermiteSpline(stamp,time,-1/rate)
    label=CubicHermiteSpline(time[::-1],stamp[::-1],-rate[::-1])
    scale=-1/(35*tau(start,1))
    finish=brentq(lambda p:-1/tau(p,1)-350*scale,start,40.)
    duration=(tau(start)-tau(finish))*scale
    cycles=finish-start
    a=cycles/np.log(10.)
    # Use the same right edge and log-frequency taper, and an equal number
    # of cycles in the unwarped reference. The envelope is arbitrary.
    t=(np.arange(d.N)-d.N)/d.FS
    def shape(warp):
        x=np.zeros_like(t)
        if warp:
            ix=t>=-duration
            u=tau(finish)-t[ix]/scale
            f=-label(u,1)/scale
            phase=label(u)-start
        else:
            ix=t>=-a*(1/35-1/350)
            f=a/(a/350-t[ix])
            phase=a*np.log(f/35.)
        r=np.log10(f/35)
        x[ix]=np.cos(2*np.pi*phase)*np.sin(.5*np.pi*np.clip(np.minimum(r,1-r)/.12,0,1))**2
        return d.fft.rfft(x)/d.FS
    y,b=shape(True),shape(False)
    return y,b,dict(name=name,start=start,finish=finish,scale=scale,
                    duration=duration,cycles=cycles,a=a)


def evaluate():
    lock=json.loads(s.LOCK.read_text())
    assert s.hashes()==lock['hashes']
    shapes,labels=[],[]
    for name in ('matched','asymmetric'):
        for start in (2.,12.):
            y,b,meta=phase(name,start)
            approx=phase(name,start,128)[0]
            meta['refinement_error']=np.linalg.norm(y-approx)/np.linalg.norm(y)
            print(meta,flush=True)
            shapes.extend((y,b))
            labels.extend((dict(**meta,kind='transfer'),dict(**meta,kind='control')))
    s.write('waveforms.csv',labels)
    shapes=np.stack(shapes)
    s.write('timing_shapes.csv',[dict(time=(i-d.N)/d.FS,**{f'wave{j}':v for j,v in enumerate(row)})
          for i,row in enumerate((d.fft.irfft(shapes)*d.FS).T) if i>=d.N-450])
    banks=s.templates()
    rows=[]
    for gps in FRESH:
        strain,valid=d.load(gps)
        for epoch in d.events().values():
            if gps<=epoch<gps+4096:
                valid[max(0,int(epoch)-gps-8):int(epoch)-gps+9]=False
        for block in range(0,4096,64):
            other=block^64
            w=d.weights(strain[:,other*d.FS:(other+64)*d.FS],valid[other:other+64])
            if w is None:
                continue
            starts=[i for i in block+np.arange(0,60,4) if valid[i:i+8].all()]
            if not starts:
                continue
            rng=np.random.default_rng(550001+gps+block)
            t0=rng.choice(starts)
            x=d.windows(strain[:,t0*d.FS:t0*d.FS+d.N])
            when=rng.uniform(3.35,3.65)
            lag=rng.uniform(-.0095,.0095)
            response=np.array([1.,np.exp(rng.uniform(-.7,.7))])[:,None]*np.exp(
                 1j*rng.uniform(0,2*np.pi,(2,1))-2j*np.pi*d.F*np.array([when,when+lag])[:,None])
            h=shapes[:,None,:]*response
            h*=12/np.sqrt((w*abs(h)**2).sum((1,2),keepdims=True))
            scores=s.full(x+h,w,banks)
            passed=s.rank(dict(zip(s.COLUMNS,scores.T)))
            for j,row in enumerate(scores):
                rows.append(dict(file=gps,gps=gps+t0+3,wave=j,**s.values(row),
                            **{m+'_pass':int(p[j]>lock['floors'][m]) for m,p in passed.items()}))
        print(gps,len(rows),flush=True)
    s.write('timing_trials.csv.gz',rows)
    result=[]
    for j,key in enumerate(labels):
        trial=[r for r in rows if r['wave']==j]
        result.append(dict(name=key['name'],start=key['start'],kind=key['kind'],n=len(trial),
                    **{m:sum(r[m+'_pass'] for r in trial) for m in s.METHODS}))
    s.write('timing_recovery.csv',result)


if __name__=='__main__':
    evaluate()
