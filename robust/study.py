"""Generate full-search trial scores. No scoring inputs from any fresh evaluation."""
import csv,gzip,json,sys,time
from pathlib import Path
from data import HERE,OUT,OLD,DATA,FRESH,CAL,digest,filename,IFOS
from fit import (score,decision,d,prior,bank,profiles,wave,pool,reference,from_file,
                 METHODS,MIN_POWER,events,variants,np)

LOCK=OUT/'lock.json'
KINDS=('log','transfer','binary','heavy')
GROUP=('single','any')
OTHER=('pool','robust','transfer','dense')
SEED=39010000


def write(path,rows):
    with (gzip.open(path,'wt',compresslevel=2,newline='') if path.suffix=='.gz' else path.open('w',newline='')) as f:
        wr=csv.DictWriter(f,fieldnames=rows[0])
        wr.writeheader()
        wr.writerows(rows)


def read(path):
    with (gzip.open(path,'rt') if path.suffix=='.gz' else path.open()) as f:
        rows=list(csv.DictReader(f))
    return {k:np.array([r[k] for r in rows],dtype=str if k in ('kind','label','variant','method','event','window') else float)
            for k in rows[0]}


def source():
    inputs=[HERE/p for p in ('data.py','family.py','study.py','fit.py','PLAN.md','results/clocks.csv','results/templates.csv')]
    inputs += [OLD/p for p in ('bank.py','scoring.py','clocks.py','fresh.py')]
    inputs += [OLD.parent/'followup'/p for p in ('detector.py','fetch.py','sphere.py','inputs.json')]
    return {str(p.relative_to(HERE.parent)):digest(p) for p in inputs}


def noise_pairs(x,live):
    return np.array([(j,(j+off)%len(x),tile) for off in d.SLIDES
           for j in np.flatnonzero(live&np.roll(live,-off)) for tile in range(4)],dtype=int).reshape(-1,3)


def screen(x,w,b,live,old):
    # Reuse the two detector transforms for all offsets. The same-site
    # shape/time maximum bounds every possible post-veto statistic.
    results=[]
    for shapes in b[:1 if old else 3]:
        p=prior.powers(x,w,shapes,2,6)
        H=p[:,0,:,5:-5]
        L=prior.ndimage.maximum_filter1d(p[:,1],11,axis=-1)[:,:,5:-5]
        scores=[]
        for off in d.SLIDES:
            ids=np.flatnonzero(live&np.roll(live,-off))
            if len(ids):
                joint=np.minimum(H[ids],L[(ids+off)%len(x)])
                scores.append(joint.reshape(len(ids),len(shapes),4,d.RATE).max((1,3)).ravel())
        results.append(np.concatenate(scores))
    return np.max(results,axis=0)


def background(x,w,b,live,pairs,old):
    ranks=np.full((len(pairs),2 if old else 4),-1.)
    keep=np.flatnonzero(screen(x,w,b,live,old)>MIN_POWER-.001)
    for begin in range(0,len(keep),24):
        ix=keep[begin:begin+24]
        i,j,t=pairs[ix].T
        a=np.stack((x[i,0],x[j,1]),axis=1)*np.exp(2j*np.pi*d.F*(t[:,None,None]-1))
        z=score(a,w,b,old)
        ranks[ix]=np.stack([decision(z,m) for m in (GROUP if old else OTHER)],axis=1)
    return ranks


def make_trials(x,w,live,curves,seed):
    # Use the same physical strain realization under every PSD. Reference
    # norm is fixed once, using the single partner as in the previous search.
    rng=np.random.default_rng(seed)
    ids=rng.choice(np.flatnonzero(live),size=min(live.sum(),6),replace=False)
    trials=[];meta=[]
    for j in ids:
        start=rng.uniform(1.5,13.)
        profile=int(rng.integers(3,7))
        a,beta,taper,lo,hi=rng.uniform([1.5,-.5,.08,32,300],[10.,.5,.18,42,390])
        log=d.logchirp(a,beta,taper,lo,hi)
        trans,pars=wave(curves[profile],start,a,beta,lo,hi,taper)
        m1,q1,s1=rng.uniform([35,.5,-.3],[100,1.,.3])
        m2,q2,s2=rng.uniform([105,.25,-.6],[260,1.,.6])
        shapes=np.stack([log,trans,d.binary(m1,q1,s1,True),d.binary(m2,q2,s2,True)])
        when=rng.uniform(3.35,3.65);lag=rng.uniform(-.0095,.0095)
        snr=int(rng.choice([8,12,20]))
        relative=np.exp(rng.uniform(-.7,.7))
        response=np.array([1.,relative])[:,None]*np.exp(1j*rng.uniform(0,2*np.pi,(2,1))-
            2j*np.pi*d.F*np.array([when,when+lag])[:,None])
        h=shapes[:,None,:]*response
        h*=snr/np.sqrt((w*abs(h)**2).sum((1,2),keepdims=True))
        trials.extend(x[j]+h)
        for k in KINDS:
            meta.append(dict(buffer=int(j),kind=k,snr=snr,a=a,beta=beta,profile=profile,start=start,
                      duration=pars['duration'],relative=relative,lag=lag,epoch=when-3,
                      mass=m1,q=q1,spin=s1,heavy_mass=m2,heavy_q=q2,heavy_spin=s2))
    return np.array(trials),meta


def rankrow(data):
    return [dict(zip(METHODS,map(float,row))) for row in data]


def stress(y,ws,b,meta):
    rows=[]
    for tag,w in variants(ws):
        z=score(y,w,b)
        ranked=np.array([decision(z,m) for m in METHODS]).T
        for j,v in enumerate(rankrow(ranked)):
            rows.append(dict(**meta[j],variant=tag,**v,log_power=z[j,0,0],sum_log=z[j,0,1],
                old_binary=z[j,3,0],added_binary=max(z[j,4,0],z[j,5,0]),
                support=z[j,6,0],transfer_power=z[j,1,0]))
    return rows


def process(gps,mode,b,curves):
    t0=time.time()
    x,good,known,clean,psds=from_file(gps)
    out={name:[] for name in ('noise','trials','stress','events')}
    for block in range(0,4096,64):
        ids=reference(psds,block)
        if ids is None:continue
        ws=[psds[i] for i in ids]
        old=ws[0];pooled=pool(ws)
        meta=dict(file=gps,block=gps+block)
        if mode!='cal':
            for name,t in known.items():
                if block<=t-gps<block+64:
                    y=events(x,good,gps,t)
                    if y is not None:
                        out['events']+=stress(y,ws,b,[dict(**meta,event=name,window=z,gps=t) for z in ('centered','grid')[:len(y)]])
        if mode=='target':continue
        starts=block+np.arange(0,60,4)
        live=np.array([clean[i:i+8].all() for i in starts])
        if not live.any():continue
        buf=d.windows(np.stack([x[:,i*d.FS:i*d.FS+d.N] for i in starts]))
        pairs=noise_pairs(buf,live)
        bg=np.hstack([background(buf,old,b,live,pairs,True),background(buf,pooled,b,live,pairs,False)])
        for (i,j,tile),r in zip(pairs,rankrow(bg)):
            out['noise'].append(dict(**meta,gps=gps+starts[i]+2+tile,shift=starts[j]-starts[i],**r))
        if mode=='cal':continue
        trials,pars=make_trials(buf,old,live,curves,SEED+gps+block)
        z=score(trials,old,b,True);p=score(trials,pooled,b)
        ranked=np.array([decision(z,m) for m in GROUP]+[decision(p,m) for m in OTHER]).T
        for i,(par,r) in enumerate(zip(pars,rankrow(ranked))):
            out['trials'].append(dict(**meta,gps=gps+starts[par['buffer']]+3,**par,**r,
                        pooled_log=p[i,0,0],pooled_transfer=p[i,1,0],pooled_dense=p[i,2,0]))
        if block%512==0:
            out['stress']+=stress(trials[:4],ws,b,[dict(**meta,gps=gps+starts[par['buffer']]+3,
                            kind=par['kind'],snr=par['snr']) for par in pars[:4]])
    print(mode,gps,{k:len(v) for k,v in out.items()},round(time.time()-t0,1),flush=True)
    return out


def floor(z):
    n=len(z)//600
    t=float(np.partition(z,-n-1)[-n-1])
    if t<MIN_POWER+.05:raise ValueError('Unsafe screen')
    return t


def verify(mode,files):
    manifest=HERE/'inputs.json' if mode=='test' else OLD.parent/'followup'/'inputs.json'
    names=json.loads(manifest.read_text())
    for name in [filename(g,site) for g in files for site in IFOS]+['events.json','H1_O3a.csv','L1_O3a.csv']:
        old=json.loads((OLD.parent/'followup'/'inputs.json').read_text())
        if digest(DATA/name)!=names.get(name,old.get(name)):raise ValueError(name)


def run(mode):
    if mode=='cal' and LOCK.exists():raise FileExistsError('Archive old calibration before regenerating.')
    if mode=='test':
        lock=json.loads(LOCK.read_text())
        assert lock['source']==source() and lock['cal_hash']==digest(OUT/'cal_noise.csv.gz')
    files={'cal':CAL,'target':(d.TEST[0],),'test':FRESH}[mode]
    verify(mode,files)
    curves=profiles();b=bank()
    total={}
    for gps in files:
        rows=process(gps,mode,b,curves)
        for k,v in rows.items():
            total.setdefault(k,[]).extend(v)
    for k,v in total.items():
        if v:
            write(OUT/(mode+'_'+k+'.csv'+('.gz' if k in ('noise','trials') else '')),v)
    if mode=='cal':
        y=read(OUT/'cal_noise.csv.gz')
        ix=y['shift']!=0
        record=dict(floors={k:floor(y[k][ix]) for k in METHODS},seconds=int(ix.sum()),
                   source=source(),cal_hash=digest(OUT/'cal_noise.csv.gz'))
        LOCK.write_text(json.dumps(record,indent=2)+'\n')
        print(record['floors'],flush=True)


if __name__=='__main__':
    run(sys.argv[1])
