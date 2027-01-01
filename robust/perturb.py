"""Exploratory PSD bias tests. Also replay all retained labeled glitch tiles."""
from study import *
from fit import PENALTY


def biases(w):
    # Multipliers apply to the two estimated spectra. They never touch strain.
    tilt=np.log(np.maximum(d.F,1)/100.)/np.log(3.5)
    for scale,shape in [('level',1.),('tilt',tilt)]:
        for i,j in ((1,1),(-1,-1),(1,-1),(-1,1),(1,0),(-1,0),(0,1),(0,-1)):
            factor=1.1**(np.array([i,j])[:,None]*shape)
            yield f'{scale}_{i:+}_{j:+}',w/factor


def details(y,b,ws,meta,spectra):
    out=[]
    for tag,w in spectra:
        z=score(y,w,b)
        ranked=np.array([decision(z,m) for m in OTHER]).T
        for j,r in enumerate(ranked):
            log=z[j,0,0]
            contrast=log-z[j,3,0]
            margin=z[j,6,0]-z[j,0,1]-PENALTY if z[j,6,0]>=0 else ''
            out.append(dict(**meta[j],variant=tag,**dict(zip(OTHER,r)),log=log,
                       contrast=contrast,excess_over_penalty=margin))
    return out


def run():
    verify('test',FRESH)
    verify('target',(d.TEST[0],))
    with (OUT/'glitches.csv').open() as f:
        tiles=sorted({int(r['tile']) for r in csv.DictReader(f) if r['retained']=='1'})
    b=bank();curves=profiles()
    out=[]
    for gps in (d.TEST[0],)+FRESH:
        x,good,known,clean,psds=from_file(gps)
        for block in range(0,4096,64):
            ids=reference(psds,block)
            if ids is None:continue
            base=gps+block
            ws=[psds[i] for i in ids]
            w=pool(ws)
            for name,t in known.items():
                if not base<=t<base+64:continue
                y=events(x,good,gps,t)
                if y is None:continue
                meta=[dict(file=gps,gps=t,kind=name,window=z) for z in ('centered','grid')[:len(y)]]
                out+=details(y,b,ws,meta,[('all',w),*biases(w)])
            if gps==d.TEST[0]:continue
            if block%512==0:
                starts=block+np.arange(0,60,4)
                live=np.array([clean[i:i+8].all() for i in starts])
                if live.any():
                    buf=d.windows(np.stack([x[:,i*d.FS:i*d.FS+d.N] for i in starts]))
                    trials,pars=make_trials(buf,ws[0],live,curves,SEED+base)
                    meta=[dict(file=gps,gps=gps+starts[p['buffer']]+3,kind=p['kind'],window='injected') for p in pars[:4]]
                    out+=details(trials[:4],b,ws,meta,[('all',w),*biases(w)])
            for t in tiles:
                if not base<=t<base+64:continue
                start=block+4*((t-base-2)//4)
                assert block<=start<=block+56 and clean[start:start+8].all()
                y=d.windows(x[:,start*d.FS:start*d.FS+d.N])*np.exp(2j*np.pi*d.F*(t-gps-start-3))
                out+=details(y[None],b,ws,[dict(file=gps,gps=t,kind='glitch',window='grid')],variants(ws))
        print(gps,len(out),flush=True)
    write(OUT/'perturb.csv',out)
    fl=json.loads(LOCK.read_text())['floors']
    rows=[]
    for k in sorted({p['kind'] for p in out}):
        part=[p for p in out if p['kind']==k]
        for tag in dict.fromkeys(p['variant'] for p in part):
            vals=[p for p in part if p['variant']==tag]
            rows.append(dict(kind=k,variant=tag,n=len(vals),**{m:sum(p[m]>fl[m] for p in vals) for m in OTHER}))
    write(OUT/'perturb_summary.csv',rows)


if __name__=='__main__':
    run()
