"""Recompute the original full-band likelihood maxima and the new alternatives."""
from bank import templates, parameters, d, np, ndimage, fft, target
from fresh import HERE, OLD, FRESH, CAL
from pathlib import Path
import csv
import gzip
import json
import sys
import time
import hashlib

OUT=HERE/'results'
OUT.mkdir(exist_ok=True)
METHODS=('base','mass','direct','guard')
CONTRAST=1.2008304595947266
PENALTY=2*np.log(360.)
MIN_LOG=10.
LOCK=OUT/'frozen.json'
COLUMNS=('log','log_net','old','mass_score','expanded','new_net','win')
GROUPS=tuple(map(len,parameters()))


def digest(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()


def hashes():
    return {str(p.relative_to(HERE.parent)):digest(p) for p in
           [HERE/x for x in ('PLAN.md','fresh.py','bank.py','scoring.py')]+
           [OLD/x for x in ('detector.py','fetch.py','confirm.py','inputs.json')]+
           [OUT/x for x in ('bank.csv','cal_noise.csv.gz','cal_injections.csv.gz')]}


def write(name,rows):
    path=OUT/name
    with (gzip.open(path,'wt',newline='') if name.endswith('.gz') else path.open('w',newline='')) as f:
        w=csv.DictWriter(f,fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)


def read(name):
    path=OUT/name
    with (gzip.open(path,'rt') if name.endswith('.gz') else path.open()) as f:
        rows=list(csv.DictReader(f))
    return {k:np.array([r[k] for r in rows],dtype=str if k in ('kind','name') else float)
            for k in rows[0]}


def rank(x):
    L=x['log']
    base=(L-x['old']>CONTRAST)
    veto=(x['expanded']>L)&(x['new_net']-x['log_net']>PENALTY)
    # A missing additional score denotes L below MIN_LOG only. Those tiles count
    # towards exposure but can never cross an admissible power floor.
    ok={'base':base, 'mass':L-np.maximum(x['old'],x['mass_score'])>CONTRAST,
        'direct':L-np.maximum(x['old'],x['expanded'])>CONTRAST,
        'guard':base&~veto}
    return {k:np.where((L>=MIN_LOG)&v,L,-1.) for k,v in ok.items()}


def cut(values):
    limit=int(len(values)*6/3600)
    t=np.partition(values,-limit-1)[-limit-1]
    if t<=MIN_LOG:
        raise ValueError("Power floor too close to computational shortcut")
    return float(t)


def powers(x,w,shapes,start=3,end=4):
    """Match the prior complex64 search exactly, omitting unused low band."""
    r=d.RATE
    n=r*d.T
    region=slice(start*r-d.LAG,end*r+d.LAG)
    data=x[:,:,:n].astype(np.complex64)
    norms=(w @ (abs(shapes)**2).T).astype(np.float32)
    filters=(w[:,None,:n]*shapes[None,:,:n].conj()).astype(np.complex64)
    out=[]
    for i in range(0,len(data),4):
        prod=data[i:i+4,:,None,:]*filters
        z=fft.ifft(prod,workers=4,norm="forward")[...,region]
        out.append(np.square(np.abs(z))/norms[None,:,:,None])
    return np.concatenate(out)


def peak(p):
    """Tile scores, network maximum and network power at the weaker-site winner."""
    h=p[:,0,:,d.LAG:-d.LAG]
    l=ndimage.maximum_filter1d(p[:,1],size=2*d.LAG+1,axis=-1)[:,:,d.LAG:-d.LAG]
    v=np.minimum(h,l).reshape(len(p),-1)
    net=(h+l).reshape(len(p),-1)
    winner=v.argmax(1)
    ix=np.arange(len(p))
    return v[ix,winner],net.max(1),net[ix,winner],winner//d.RATE


def extra(x,w,banks):
    # Chunk the 360 new shapes. Resolve score ties by first shape/time.
    ans=np.full((len(x),4),-1.)
    offset=30
    for j,b in enumerate(banks[2:]):
        for sub in range(0,len(b),48):
            shapes=b[sub:sub+48]
            value,_,network,win=peak(powers(x,w,shapes))
            if j==0:
                ans[:,0]=value
            better=value>ans[:,1]
            ans[better,1:]=np.column_stack((value,network,offset+win))[better]
            offset+=len(shapes)
    return ans


def full(x,w,banks):
    out=np.full((len(x),7),-1.)
    out[:,0],out[:,1],_,_=peak(powers(x,w,banks[0]))
    out[:,2]=peak(powers(x,w,banks[1]))[0]
    # No pruning for injections or catalog events.
    out[:,3:]=extra(x,w,banks)
    return out


def noise(x,w,banks,live):
    """Match every log and original binary. Only expand tiles that can pass."""
    base=[]
    for shapes in banks[:2]:
        p=powers(x,w,shapes,2,6)
        h=p[:,0,:,d.LAG:-d.LAG]
        l=ndimage.maximum_filter1d(p[:,1],size=2*d.LAG+1,axis=-1)[:,:,d.LAG:-d.LAG]
        scores=[]
        for off in d.SLIDES:
            L=np.roll(l,-off,axis=0)
            def best(a):
                return a.reshape(len(x),len(shapes),4,d.RATE).max((1,3))
            scores.append(np.stack([best(np.minimum(h,L)),best(h+L)],axis=-1))
        base.append(np.stack(scores))
    rows=[]
    for j,off in enumerate(d.SLIDES):
        for i in np.flatnonzero(live&np.roll(live,-off)):
            for tile in range(4):
                rows.append([i,(i+off)%len(x),tile,*base[0][j,i,tile],base[1][j,i,tile,0]])
    if not rows:
        return []
    a=np.full((len(rows),10),-1.)
    a[:,:6]=rows
    ix=np.flatnonzero(a[:,3]>=MIN_LOG)
    # Time-translate each selected H/L pair so its target tile starts at 3 s.
    # An integer circular rotation is exact in the periodic, tapered FFT buffer.
    if len(ix):
        i,k,t=a[ix,:3].astype(int).T
        pair=np.stack((x[i,0],x[k,1]),axis=1)
        pair*=np.exp(2j*np.pi*d.F*(t[:,None,None]-1))
        for p in range(0,len(ix),20):
            a[ix[p:p+20],6:]=extra(pair[p:p+20],w,banks)
    return a


def injections(x,w,seed):
    ordinary,params=d.inject(x,w,seed)
    rng=np.random.default_rng(seed+2000000000)
    heavy=[]
    moved=[]
    for i,p in enumerate(params):
        mass,q,spin=rng.uniform([105,.25,-.6],[260,1,.6])
        epoch=rng.random()
        delta=epoch-p['epoch']
        p.update(heavy_mass=mass,heavy_q=q,heavy_spin=spin,uniform_epoch=epoch)
        moved.append(x[i]+(ordinary[i]-x[i])*np.exp(-2j*np.pi*d.F*delta))
        response=np.array([1.,p['relative']])[:,None]*np.exp(
            1j*np.array([p['H_phase'],p['L_phase']])[:,None]-
            2j*np.pi*d.F*(3+p['epoch']+np.array([0.,p['lag']])[:,None]))
        h=d.binary(mass,q,spin,True)[None]*response
        heavy.append(x[i]+p['snr']*h/np.sqrt((w*abs(h)**2).sum()))
    return np.concatenate((ordinary,heavy,moved)),params


def values(row):
    return dict(zip(COLUMNS,row))


def process(gps,banks,cal=False):
    strain,good=d.load(gps)
    known={n:t for n,t in d.events().items() if gps<=t<gps+4096}
    clean=good.copy()
    for t in known.values():
        clean[max(0,int(t)-gps-8):int(t)-gps+9]=False
    out={'noise':[],'injections':[],'events':[]}
    for block in range(0,4096,64):
        other=block^64
        w=d.weights(strain[:,other*d.FS:(other+64)*d.FS],clean[other:other+64])
        if w is None:
            continue
        starts=block+np.arange(0,60,4)
        live=np.array([clean[i:i+8].all() for i in starts])
        x=d.windows(np.stack([strain[:,i*d.FS:(i+8)*d.FS] for i in starts]))
        meta=dict(file=gps,block=gps+block)
        for row in noise(x,w,banks,live):
            i,k,t=row[:3].astype(int)
            out['noise'].append(dict(**meta,gps=gps+starts[i]+2+t,
                shift=int(starts[k]-starts[i]),**values(row[3:])))
        if live.any():
            trial,params=injections(x,w,d.SEED+gps+block)
            for j,kind in enumerate(('log','binary','heavy','uniform')):
                ids=np.flatnonzero(live)
                scores=full(trial[ids+j*len(x)],w,banks)
                for i,row in zip(ids,scores):
                    out['injections'].append(dict(**meta,gps=gps+starts[i]+3,kind=kind,
                                                **params[i],**values(row)))
        for name,t in known.items():
            if block<=t-gps<block+64:
                start=round((t-gps-3.5)*d.FS)
                if start<0 or start+d.N>4096*d.FS or not good[start//d.FS:(start+d.N+d.FS-1)//d.FS].all():
                    continue
                y=d.windows(strain[:,start:start+d.N])[None]
                out['events'].append(dict(**meta,gps=t,name=name,**values(full(y,w,banks)[0])))
    return out


def lock():
    noise_data=read('cal_noise.csv.gz')
    shifts=noise_data['shift']!=0
    floors={k:cut(v[shifts]) for k,v in rank(noise_data).items()}
    np.testing.assert_allclose(floors['base'],15.528522491455078,rtol=0,atol=1e-5)
    result=dict(floors=floors,contrast=CONTRAST,guard=PENALTY,hashes=hashes())
    if LOCK.exists():
        raise FileExistsError("Use a new results directory to recalibrate.")
    LOCK.write_text(json.dumps(result,indent=2)+'\n')
    print(LOCK.read_text())


def run(mode):
    if mode=='test':
        assert hashes()==json.loads(LOCK.read_text())['hashes']
    elif mode=='cal' and LOCK.exists():
        raise FileExistsError("Use a new results directory to recalibrate.")
    banks=templates()
    if mode=='cal':
        write('bank.csv',[dict(index=j,mass=m,ratio=q,spin=s)
                          for j,(m,q,s) in enumerate(sum(parameters(),[]))])
        y,w=target()
        write('target.csv',[dict(name='GW190706_222641',**values(full(y,w,banks)[0]))])
    allrows={'noise':[],'injections':[],'events':[]}
    for gps in (CAL if mode=='cal' else FRESH):
        start=time.time()
        rows=process(gps,banks)
        for k,r in rows.items():
            allrows[k].extend(r)
        print(gps,{k:len(v) for k,v in rows.items()},round(time.time()-start,1),flush=True)
    for k,r in allrows.items():
        write(mode+'_'+k+'.csv'+('' if k=='events' else '.gz'),r)
    if mode=='cal':
        lock()


if __name__=='__main__':
    run({'cal':'cal','test':'test'}[sys.argv[1]])
