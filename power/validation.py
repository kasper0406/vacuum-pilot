"""Recompute the soft-veto comparison, with the original two samples kept separate."""
from confirm_soft import CONF,frozen
from soft import add,calibrate
from report import *
from unittest.mock import patch
import report
from extra_pairs import EXTRA

CHECK=('previous','combined','soft')
COMPARE=[('previous','combined'),('previous','soft'),('combined','soft')]


def labels(tag,bg):
    if tag!='extra':return label_data(bg,tag)
    with (ROOT/'extra_labels.csv').open() as f:rows=list(csv.DictReader(f))
    hit=np.zeros(len(bg['file']),bool)
    for site,stamps in zip(IFOS,[bg['gps'],bg['gps']+bg['shift']]):
        hit |= np.isin(stamps,[int(r['tile']) for r in rows if r['ifo']==site])
    return rows,hit


def safety(tag,bg,gt,y,gl,mode,cut,put):
    # Count distinct site-seconds rather than repeated, correlated slides.
    ix0={int(t):j for j,t in enumerate(bg['gps']) if bg['shift'][j]==0}
    for site,stamps in zip(IFOS,[bg['gps'],bg['gps']+bg['shift']]):
        selected={}
        for r in sorted(gl[0],key=lambda q:float(q['snr'])):
            if r['ifo']==site and int(r['tile']) in ix0:selected[int(r['tile'])]=r['ml_label']
        ix=np.flatnonzero((bg['shift']!=0)&np.isin(stamps,list(selected)))
        for t in np.unique(stamps[ix]):
            q=ix[stamps[ix]==t]
            put('parents',dict(mode=mode,site=site,second=t,label=selected[t],n=len(q),
                               **{m:(bg[m][q]>cut[m]).sum() for m in CHECK}))
    for k in KINDS[:3]:
        on=np.flatnonzero((gt['kind']==k)&(gt['glitch_tile']==1));off=on+3
        np.testing.assert_array_equal(gt['label_second'][on],gt['label_second'][off])
        ok=np.ones(len(on),bool)
        for group in (on,off):
            jj=[ix0[int(t)] for t in gt['gps'][group]]
            for m in CHECK:ok &= bg[m][jj]<=cut[m]
        for label,valid in [('all',np.ones(len(on),bool)),('quiet_before_injection',ok)]:
            for m in CHECK:
                put('control',dict(mode=mode,kind=k,method=m,subset=label,n=valid.sum(),
                     on=(gt[m][on[valid]]>cut[m]).sum(),control=(gt[m][off[valid]]>cut[m]).sum()))
        z=y['kind']==k
        for g in np.unique(y['file']):
            ix=z&(y['file']!=g)
            put('omit',dict(mode=mode,kind=k,omit=int(g),n=ix.sum(),**{m:(y[m][ix]>cut[m]).sum() for m in CHECK}))
        a=y['previous']>cut['previous'];b=y['soft']>cut['soft']
        for j in np.flatnonzero(z&(a!=b)):
            put('discordant',dict(mode=mode,kind=k,gps=int(y['gps'][j]),outcome='lost' if a[j] else 'gained',
                **{u:y[u][j] for u in ('snr','ratio','p','a','previous','combined','soft','near','lognet','R')}))


def boundary(bg,tr,rep,point,put):
    F=files(tr)
    for m in ('combined','soft'):
        cap=MIN*MAXR
        c=rep[m]
        for k in KINDS:
            ix=tr['kind']==k
            a=tr[m][ix]
            wt=W[:,F[ix]]
            ref=bootstrap(tr['previous'][ix],rep['previous'],F[ix])
            h=a[None,:]>c[:,None]
            eff=(wt*h).sum(1)/wt.sum(1)
            lo=bootstrap(a,np.maximum(c,cap),F[ix])
            pos=(tr['A'][ix][None,:]<MIN)&(tr['R'][ix][None,:]>c[:,None])
            hi=(wt*(h|pos)).sum(1)/wt.sum(1)
            def limit(e):return -limits(100*(e-ref))[2]
            put('boundary',dict(method=m,kind=k,cut=point[m],cap=cap,minimum_cut=c.min(),
                affected_orders=REP[c<cap].sum(),all_orders=REP.sum(),loss95=limit(eff),
                loss95_best=limit(hi),loss95_worst=limit(lo)))


def analyze(tag):
    lock=json.loads(CONF.read_text())
    assert lock['source']==frozen()
    out={}
    def put(k,r):out.setdefault(k,[]).append(r)
    bg=add(load(tag,'noise'));y=add(load(tag,'trials'));gt=add(load(tag,'glitch_trials'))
    gl=labels(tag,bg)
    f=lock['floors']
    levels={'fixed':(f,{m:np.full(len(W),t) for m,t in f.items()}),'matched':floors(bg)}
    if tag!='mergers':
        q,_=floors(add(load('mergers','noise')))
        levels['transport']=(q,{m:np.full(len(W),t) for m,t in q.items()})
    for mode,(cut,rep) in levels.items():
        bg_report(bg,gl,cut,rep,mode,put)
        sample_report(y,mode,cut,rep,put)
        for g in ('on_glitch','control'):sample_report(gt,mode,cut,rep,put,g)
        paired_glitch(gt,mode,cut,rep,put)
        safety(tag,bg,gt,y,gl,mode,cut,put)
        if mode=='matched':boundary(bg,y,rep,cut,put)
        if tag=='mergers':
            for src in ('mergers','target'):events_report(add(load(src,'events')),mode,cut,put)
    for name,r in out.items():write(OUT/f'validation_{tag}_{name}.csv',r)
    print(tag,'done',flush=True)


def run(tags):
    # Use the same comparison functions and thresholds for this subset.
    with patch.object(report,'METHODS',CHECK),patch.object(report,'PAIRS',COMPARE):
        for tag in tags:analyze(tag)


if __name__=='__main__':run(sys.argv[1:] or (*TAGS,'extra'))
