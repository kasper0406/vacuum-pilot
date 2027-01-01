"""Frozen experiment driver. No test run before the calibration record."""
from ranking import *
from concurrent.futures import ProcessPoolExecutor
import csv,gzip,json,sys,time

LOCK=OUT/'lock.json'
KINDS=('log','power','clock','binary','heavy')
SEED=91073011
ORIG=ROOT.parent/'robust'
TAGS=('mergers','rich')
TABLES=('noise','trials','events','glitch_trials')


def getlabels():
    rows=[]
    for site in IFOS:
        with (DATA/f'{site}_O3a.csv').open() as f:
            for r in csv.DictReader(f):
                t=int(float(r['event_time']))
                if t//4096*4096 not in FILES or float(r['ml_confidence'])<.9 or not 32<=float(r['peak_frequency'])<=400:
                    continue
                if r['ml_label'] in ('Chirp','No_Glitch','None_of_the_Above'):continue
                q={k:r[k] for k in ('event_time','ifo','gravityspy_id','ml_label','ml_confidence','snr','peak_frequency')}
                rows.append(dict(tile=t,**q))
    return rows


def labels_map(rows):
    by_sec={}
    for r in sorted(rows,key=lambda a:float(a['snr'])):
        by_sec[int(r['tile'])]=float(r['event_time'])
    return by_sec


def inject(rng,w,curves,when=None):
    s=rng.uniform(1.5,13.)
    j=int(rng.integers(3,7))
    a,beta,taper,lo,hi,p=rng.uniform([1.5,-.5,.08,32,300,1.10],[10.,.5,.18,42,390,2.1])
    log=d.logchirp(a,beta,taper,lo,hi)
    pw=power_law(p,a,beta,lo,hi,taper)
    tr,_=wave(curves[j],s,a,beta,lo,hi,taper)
    m1,q1,s1=rng.uniform([35,.5,-.3],[100,1.,.3])
    m2,q2,s2=rng.uniform([105,.25,-.6],[260,1.,.6])
    special=when is not None
    h=[log,pw,tr]
    if not special:h.extend([d.binary(m1,q1,s1,True),d.binary(m2,q2,s2,True)])
    if not special:when=rng.uniform(.35,.65)
    lag=rng.uniform(-.0095,.0095)
    snr=int(rng.choice([8,12,20]))
    ratio=np.exp(rng.uniform(-.7,.7))
    phi=rng.uniform(0,2*np.pi,(2,1))
    response=np.array([1.,ratio])[:,None]*np.exp(1j*phi-2j*np.pi*d.F*np.array([3+when,3+when+lag])[:,None])
    v=np.stack(h)[:,None,:]*response
    v*=snr/np.sqrt((w*abs(v)**2).sum((1,2),keepdims=True))
    meta=dict(a=a,beta=beta,p=p,taper=taper,lo=lo,hi=hi,profile=j,start=s,snr=snr,lag=lag,ratio=ratio,epoch=when,
              Hphase=phi[0,0],Lphase=phi[1,0],mass=m1,q=q1,spin=s1,heavy_mass=m2,heavy_q=q2,heavy_spin=s2)
    return v,meta


def save_scores(table,pars,z):
    for meta,features_row,rank in zip(pars,z,ranks(z)):
        table.append(dict(**meta,**dict(zip(FIELDS,features_row)),**dict(zip(METHODS,rank))))


def background_rows(buf,w,b,live,meta,starts):
    pairs=noise_pairs(buf,live)
    sel,f=background(buf,w,b,live,pairs)
    ranks0=np.full((len(pairs),len(METHODS)),-1.)
    ranks0[sel]=ranks(f)
    details={k:j for j,k in enumerate(sel)}
    for j,((h,l,t),rank) in enumerate(zip(pairs,ranks0)):
        yield dict(**meta,gps=meta['file']+starts[h]+2+t,shift=starts[l]-starts[h],
            **dict(zip(METHODS,rank)),**dict(zip(FIELDS,f[details[j]] if j in details else ['']*len(FIELDS))))


def trials(buf,live,w0,w,b,cs,meta,starts,labels):
    block=meta['block'];gps=meta['file']
    ys=[];pars=[];special=[];pairs=[]
    rng=np.random.default_rng(SEED+block)
    for j in rng.choice(np.flatnonzero(live),size=min(live.sum(),6),replace=False):
        h,p=inject(rng,w0,cs)
        ys.extend(buf[j]+h)
        pars.extend(dict(**meta,gps=gps+starts[j]+3,kind=k,**p) for k in KINDS)
    # Force chirp upper crossing or log endpoint into a real labeled second.
    # Replay identical vectors at the same fractional time 4+ seconds away.
    for j in np.flatnonzero(live):
        for tile in range(4):
            t=gps+starts[j]+2+tile
            if t not in labels:continue
            opt=[k for k in np.flatnonzero(live) if abs(k-j)>=2 and
                 all(gps+starts[k]+2+tile+q not in labels for q in (-1,0,1))]
            if not opt:continue
            control=min(opt,key=lambda k:(abs(k-j),k))
            h,p=inject(np.random.default_rng(2*SEED+t),w0,cs,labels[t]-t)
            for k,gl in [(j,1),(control,0)]:
                y=buf[k]*np.exp(2j*np.pi*d.F*(tile-1))
                special.extend(y+h)
                pairs.extend(dict(**meta,gps=gps+starts[k]+2+tile,label_second=t,glitch_tile=gl,kind=kind,**p)
                             for kind in KINDS[:3])
    out=[];extra=[]
    for table,data,params in ((out,ys,pars),(extra,special,pairs)):
        for start in range(0,len(data),24):
            save_scores(table,params[start:start+24],features(np.stack(data[start:start+24]),w,b))
    return out,extra


def process(gps):
    t0=time.time()
    b=banks();cs=profiles()
    cal=gps in CAL;target=gps in TARGET
    labels=labels_map(getlabels()) if gps in FILES else {}
    x,good,known,clean,psds=from_file(gps)
    tables={k:[] for k in TABLES}
    for block in range(0,4096,64):
        ids=reference(psds,block)
        if ids is None:continue
        ws=[psds[i] for i in ids];w=pool(ws)
        meta=dict(file=gps,block=gps+block)
        if not cal:
            for name,t in known.items():
                if not block<=t-gps<block+64:continue
                y=events(x,good,gps,t)
                if y is None:continue
                for tag,ww in variants(ws):
                    pars=[dict(**meta,gps=t,event=name,variant=tag,window=view) for view in ('centered','grid')[:len(y)]]
                    save_scores(tables['events'],pars,features(y,ww,b))
        if target:continue
        starts=block+np.arange(0,60,4)
        live=np.array([clean[i:i+8].all() for i in starts])
        if not live.any():continue
        buf=d.windows(np.stack([x[:,i*d.FS:i*d.FS+d.N] for i in starts]))
        tables['noise'].extend(background_rows(buf,w,b,live,meta,starts))
        if not cal:
            main,pairs=trials(buf,live,ws[0],w,b,cs,meta,starts,labels)
            tables['trials'].extend(main)
            tables['glitch_trials'].extend(pairs)
    print(gps,{k:len(v) for k,v in tables.items()},round(time.time()-t0,1),flush=True)
    return tables


def threshold(z):
    n=len(z)//600
    return float(np.partition(z,-n-1)[-n-1])


def verify(gpslist):
    old=json.loads((ROOT.parent/'followup/inputs.json').read_text())
    old.update(json.loads((ORIG/'inputs.json').read_text()))
    if set(gpslist).intersection(FILES):
        for tag in TAGS:old.update(json.loads((ROOT/(tag+'.json')).read_text()))
    for f in [filename(g,s) for g in gpslist for s in IFOS]+['events.json','H1_O3a.csv','L1_O3a.csv']:
        if digest(DATA/f)!=old[f]:raise ValueError(f)


def source():
    from study import source as earlier
    files=[ROOT/f for f in ('experiment.py','fetch_more.py','ranking.py','probe.py','PLAN.md')]
    files+=[ORIG/f for f in ('analytic_test.py','surrogate.py','inputs.json','results/clocks.csv','results/templates.csv')]
    return dict(earlier(),**{str(f.relative_to(ROOT.parent)):digest(f) for f in files})


def write_tables(tag,gpslist):
    verify(gpslist)
    tables={k:[] for k in TABLES}
    with ProcessPoolExecutor(2) as pool:
        for record in pool.map(process,gpslist):
            for k in TABLES:tables[k].extend(record[k])
    for k,v in tables.items():
        if v:write(OUT/f'{tag}_{k}.csv.gz',v)
    return tables


def run(mode):
    if mode=='cal':
        if LOCK.exists():raise FileExistsError('Archive calibration first.')
        hashes=source()
        r=write_tables('cal',CAL)['noise']
        slides=[q for q in r if q['shift']!=0]
        floors={m:threshold(np.array([q[m] for q in slides])) for m in METHODS}
        print(floors,flush=True)
        for m,v in floors.items():assert v>MIN*(1 if m in FLOOR_FIELDS else MAXR)+.01
        assert hashes==source()
        LOCK.write_text(json.dumps(dict(source=hashes,cal=digest(OUT/'cal_noise.csv.gz'),floors=floors,
            slide_seconds=len(slides)),indent=2)+'\n')
    elif mode=='target':
        write_tables(mode,TARGET)
    elif mode in TAGS:
        lock=json.loads(LOCK.read_text())
        assert lock['source']==source() and lock['cal']==digest(OUT/'cal_noise.csv.gz')
        write_tables(mode,MERGERS if mode=='mergers' else RICH)
        assert lock['source']==source()
    else:raise ValueError(mode)


if __name__=='__main__':run(sys.argv[1])
