"""Recompute all comparisons offline from archived scores and label subset."""
from experiment import *
from metrics_run import W,REP,limits

COLUMNS=('kind','event','window','variant')
PAIRS=[('previous','combined'),('logs','combined'),('wide','combined'),('weighted','combined'),
       ('weighted','glitch'),('weighted','ambiguity'),('glitch','combined'),('ambiguity','combined'),
       ('wide','weighted'),('both_min','combined'),('win_only','combined'),('previous','wide')]


def load(tag,table):
    path=OUT/f'{tag}_{table}.csv.gz'
    with gzip.open(path,'rt') as f:
        it=csv.reader(f)
        keys=next(it); data=list(it)
    return {k:np.array([(r[j] or 'nan') for r in data],dtype=str if k in COLUMNS else float)
            for j,k in enumerate(keys)}


def files(x):
    ids,index=np.unique(x['file'],return_inverse=True)
    assert len(ids)==6
    return index


def floors(bg):
    f=files(bg);sl=bg['shift']!=0
    N=W@np.bincount(f[sl],minlength=6)
    point={};rep={}
    for m in METHODS:
        z=bg[m]
        ids=np.flatnonzero(sl&(z>0))
        ids=ids[np.argsort(-z[ids])]
        counts=np.cumsum(W[:,f[ids]],axis=1)
        assert np.all(counts[:,-1]>N//600)
        rep[m]=z[ids[np.argmax(counts>(N//600)[:,None],axis=1)]]
        point[m]=threshold(z[sl])
        # A >= MIN is a locked part of the statistic, including replicates.
        # Audit when it can matter separately in boundary.py.
        assert min(point[m],rep[m].min())>=MIN
        assert (z[sl]>point[m]).sum()==sl.sum()//600
    return point,rep


def label_data(bg,tag):
    fn=ROOT/'labels.csv'
    if not fn.exists():write(fn,getlabels())
    with fn.open() as f:
        rows=[r for r in csv.DictReader(f) if int(r['tile'])//4096*4096 in (MERGERS if tag=='mergers' else RICH)]
    mask=[]
    for site,stamps in zip(IFOS,[bg['gps'],bg['gps']+bg['shift']]):
        mask.append(np.isin(stamps,[int(r['tile']) for r in rows if r['ifo']==site]))
    return rows,mask[0]|mask[1]


def bootstrap(z,cut,dates):
    weights=W[:,dates]
    return (weights*(z[None,:]>cut[:,None])).sum(1)/weights.sum(1)


def paired(a,b,boot,meta):
    lo,hi,p05=limits(boot*100)
    return dict(**meta,n=len(a),before=a.sum(),after=b.sum(),lost=(a&~b).sum(),gained=(~a&b).sum(),
        change_pp=(b.mean()-a.mean())*100,low=lo,high=hi,upper_loss_95=-p05)


def bg_report(bg,gl,cut,rep,mode,put):
    dates=files(bg)
    sl=bg['shift']!=0
    labels=gl[1]
    sel={'slides':sl,'zero':~sl,'glitch':(~sl)&labels,'glitch_slide':sl&labels,
         'other_slide':sl&~labels,'other_zero':(~sl)&~labels}
    for scope,i in sel.items():
        n=i.sum();F=dates[i];seconds=np.bincount(F,minlength=6)
        unit=3600 if scope in ('slides','zero') else 100
        hit={};boot={}
        for m in METHODS:
            z=bg[m][i]
            h=z>cut[m]
            hit[m]=h
            good=z>0
            counts=np.bincount(F,weights=h,minlength=6)
            # Scores absent after a veto have no chance of crossing a floor.
            boot[m]=(W[:,F[good]]*(z[None,good]>rep[m][:,None])).sum(1)/(W@seconds)
            lo,hi,_=limits(unit*boot[m])
            put('rates',dict(mode=mode,scope=scope,method=m,floor=cut[m],n=n,hits=h.sum(),
                 unit='per_hour' if unit==3600 else 'percent',rate=unit*h.mean(),low=lo,high=hi))
            for gps,num,c in zip(np.unique(bg['file']),seconds,counts):
                put('dates',dict(mode=mode,scope=scope,method=m,file=int(gps),n=num,hits=int(c)))
        if scope in ('glitch','glitch_slide','zero'):
            for a,b in PAIRS:
                put('background_changes',paired(hit[a],hit[b],boot[b]-boot[a],
                                   dict(mode=mode,scope=scope,reference=a,method=b)))
    by_time={int(bg['gps'][j]):j for j in np.flatnonzero(~sl)}
    for r in gl[0]:
        j=by_time.get(int(r['tile']))
        put('glitches',dict(mode=mode,**r,retained=int(j is not None),
                   **{m:int(bg[m][j]>cut[m]) if j is not None else '' for m in METHODS}))


def sample_report(x,mode,cut,rep,put,which='regular'):
    idx=files(x)
    for k in (KINDS if which=='regular' else KINDS[:3]):
        mask=x['kind']==k
        if which!='regular':mask&=x['glitch_tile']==int(which=='on_glitch')
        for snr in (0,8,12,20):
            ix=mask&((x['snr']==snr) if snr else True)
            if np.unique(idx[ix]).size<6 and snr:continue
            meta=dict(mode=mode,sample=which,kind=k,snr=snr)
            F=idx[ix];hit={};boot={}
            for m in METHODS:
                z=x[m][ix]
                hit[m]=z>cut[m]
                boot[m]=bootstrap(z,rep[m],F)
                lo,hi,_=limits(100*boot[m])
                put('sensitivity',dict(**meta,method=m,n=len(z),hits=hit[m].sum(),percent=100*hit[m].mean(),low=lo,high=hi))
            for a,b in PAIRS:
                put('changes',paired(hit[a],hit[b],boot[b]-boot[a],dict(**meta,reference=a,method=b)))
        if which=='regular':
            groups={'file':x['file'],'ratio':np.where(abs(np.log(x['ratio']))<.35,'central','unequal')}
            if k in KINDS[:3]:
                groups.update({'cycles':np.where(x['a']<3,'short',np.where(x['a']<6,'medium','long'))})
            if k=='power':groups['p']=np.where(x['p']<1.3,'low',np.where(x['p']>1.9,'high','middle'))
            for field,values in groups.items():
                for v in np.unique(values):
                    ix=mask&(values==v)
                    put('subgroups',dict(mode=mode,kind=k,field=field,group=v,n=ix.sum(),
                                      **{m:(x[m][ix]>cut[m]).sum() for m in METHODS}))


def paired_glitch(x,mode,cut,rep,put):
    idx=files(x)
    for k in KINDS[:3]:
        a=(x['kind']==k)&(x['glitch_tile']==0);b=(x['kind']==k)&(x['glitch_tile']==1)
        assert (x['label_second'][a]==x['label_second'][b]).all()
        for m in METHODS:
            va=x[m][a];vb=x[m][b]
            delta=bootstrap(vb,rep[m],idx[b])-bootstrap(va,rep[m],idx[a])
            put('overlap',paired(va>cut[m],vb>cut[m],delta,dict(mode=mode,kind=k,method=m)))


def events_report(e,mode,cut,put):
    for name in np.unique(e['event']):
        for view in ('centered','grid','both'):
            ix=(e['event']==name)&((e['window']==view) if view!='both' else True)
            if not ix.any():continue
            for typ,q in [('nominal',ix&(e['variant']=='all')),('replays',ix)]:
                put('events',dict(mode=mode,event=name,window=view,group=typ,n=q.sum(),
                               **{m:(e[m][q]>cut[m]).sum() for m in METHODS}))


def breakdown(x,cut,mode,put):
    f=np.stack([x[k] for k in FIELDS],axis=1)
    g,(solo,split,chi,amb)=gates(f)
    for k in KINDS:
        mask=(x['kind']==k)
        losses=mask&(x['previous']>cut['previous'])&(x['combined']<=cut['combined'])
        checks=[('bank_or_old_veto',~g['weighted']),('ambiguity_only',amb&~(solo|split|chi)),
             ('glitch_only',~amb&(solo|split|chi)),('both_vetoes',amb&(solo|split|chi)),('rank_floor',np.ones(len(mask),bool))]
        r=dict(mode=mode,kind=k,lost=losses.sum())
        for label,flag in checks:
            r[label]=(losses&flag).sum()
            losses &= ~flag
        put('attribution',r)


def run(tag):
    out={}
    def put(k,r):out.setdefault(k,[]).append(r)
    bg=load(tag,'noise');tr=load(tag,'trials');gt=load(tag,'glitch_trials')
    labels=label_data(bg,tag)
    fl=json.loads(LOCK.read_text())['floors']
    levels={'fixed':(fl,{m:np.full(len(W),t) for m,t in fl.items()}),'matched':floors(bg)}
    if tag=='rich':
        q,_=floors(load('mergers','noise'))
        levels['transport']=(q,{m:np.full(len(W),t) for m,t in q.items()})
    for mode,(cut,rep) in levels.items():
        bg_report(bg,labels,cut,rep,mode,put)
        sample_report(tr,mode,cut,rep,put)
        for group in ('on_glitch','control'):sample_report(gt,mode,cut,rep,put,group)
        paired_glitch(gt,mode,cut,rep,put)
        breakdown(tr,cut,mode,put)
        if tag=='mergers':
            for src in ('mergers','target'):events_report(load(src,'events'),mode,cut,put)
    for name,rows in out.items():write(OUT/f'{tag}_{name}.csv',rows)
    print(tag,'done',flush=True)


if __name__=='__main__':
    for tag in sys.argv[1:] or TAGS:run(tag)
