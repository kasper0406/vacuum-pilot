"""Frozen ranking and paired synthetic-wave tests on one verified pair at a time."""
from collections import defaultdict
import numpy as np
from sample import RAW,SITES,filename,inputs
import run_search
from forward import s,r,d,banks,rad,draw
from long_sweeps import longer
from phase_probe import signals
from binary_check import model,BANDS,LEVELS
from direction import direction

VIEWS = {174:lambda:banks()[1],302:longer}
ORIGINAL = s.SHIFTS.copy()
assert len(ORIGINAL)==46 and ORIGINAL[0]==0
MODELS = ('clock','quadrupole','pulsed')
HEIGHTS = (1.,2.)
SAMPLES = dict(validation=24,survey=4)


def load(g):
    # The noise and mask routines use the public metadata in the O3b directory.
    # Only the location of the freshly downloaded strain files differs.
    run_search.DATA = RAW
    return run_search.masks(g)


def binaries(a,rng,w):
    resp,lag = rad.antenna(a['second']+.5,*[a[k] for k in ('ra','dec','psi')])
    phase = np.exp(-2j*np.pi*d.F*(3.5+np.array([0.,lag]))[:,None])
    for name,lo,hi,qmin,smin in BANDS:
        mass,q,spin = rng.uniform([lo,qmin,smin],[hi,1.,.6])
        h = model(mass,q,spin,a['cosi'],a['phase'])
        v = (resp@h)*phase
        v /= np.sqrt((w*abs(v)**2).sum())
        a.update({name+'_mass':mass,name+'_q':q,name+'_spin':spin})
        for level in LEVELS:
            yield 'binary_'+name,level,v*level


def synthetic(a,y,rng,w,validation):
    wave,items = signals(a)
    for z,item in zip(wave,items):
        if item['omega']==10.:
            name = {1.5:'short',6.:'medium',13.:'long'}[item['start']]
            yield name+'_'+item['kind'],item['hrss22'],z
    for j,k in enumerate(MODELS):
        for level in HEIGHTS:
            yield k,level,y[j]*level
    if validation:
        yield from binaries(a,rng,w)


def trials(stage,g,x,blocks,views):
    valid = stage=='validation'
    rng = np.random.default_rng([390202720 if valid else 390202722,g])
    brng = np.random.default_rng([390202721,g])
    pars,rows = [],[]
    for trial in range(SAMPLES[stage]):
        t = rng.uniform(0,60*len(blocks))
        i = list(blocks)[int(t)//60]
        ix = np.array([int(t)%60])
        sec,epoch = g+i+2+int(t)%60,t-int(t)
        w = r.pool(blocks[i])
        noise = s.recenter(s.windows(x,i),ix,ix)
        y,meta = draw(rng,sec,epoch)
        a = dict(file=g,trial=trial,second=sec,**meta)
        batch = list(synthetic(a,y,brng,w,valid))
        pars.append(a)
        ys = np.concatenate([noise,noise+np.stack([item[2] for item in batch])])
        fields = [dict(file=g,trial=trial,kind=k,level=level) for k,level,z in batch]
        for n,b in views.items():
            z,q = s.score(ys,w,b)
            for j,entry in enumerate(fields,1):
                entry['pre'+str(n)] = q[0]
                entry['score'+str(n)] = q[j]
                entry['offset'+str(n)] = z[j,r.INDEX['sample']]/d.RATE-epoch
        rows.extend(fields)
    return pars,rows


def extra(rows,buf,w,b,g,i):
    # Identical calculation in real and shifted data, even for penalized peaks.
    tail = [a for a in rows if a['score']>25.]
    for start in range(0,len(tail),6):
        group = tail[start:start+6]
        idx = [np.array([int(t[k])-g-i-2 for t in group]) for k in ('second','other')]
        f,v = direction(s.recenter(buf,*idx),w,b)
        for t,pos,neg in zip(group,f,v):
            if pos+.01<t['score']:
                raise ValueError('inconsistent direction score')
            t.update(forward=pos,reverse=neg)


def evaluate(g,stage):
    x,blocks,info = load(g)
    if not blocks:
        raise ValueError(f'No eligible blocks for {g}')
    valid = stage=='validation'
    views = {k:VIEWS[k]() for k in ([174,302] if valid else [302])}
    pars,inject = trials(stage,g,x,blocks,views)
    hits = []
    try:
        s.SHIFTS = ORIGINAL[1:] if valid else ORIGINAL
        for i,ws in blocks.items():
            buf,w = s.windows(x,i),r.pool(ws)
            for n,b in views.items():
                rows = list(s.triggers(buf,w,b,g,i))
                if valid:
                    hits.extend(dict(shapes=n,second=a['second'],shift=a['shift'],score=a['score'])
                                for a in rows)
                else:
                    extra(rows,buf,w,b,g,i)
                    hits.extend(rows)
    finally:
        s.SHIFTS = ORIGINAL
    hashes = {filename(g,k):inputs.digest(RAW/filename(g,k)) for k in SITES}
    return dict(stage=stage,live=info,hashes=hashes,placements=pars,trials=inject,passing=hits)
