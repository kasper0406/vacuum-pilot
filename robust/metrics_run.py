"""Recompute fixed and equal-rate results and exact whole-file bootstrap distribution."""
from study import *
from evaluate import bootstrap_weights

W,REP=bootstrap_weights()
K=KINDS
PAIRS=[('single','any'),('single','pool'),('pool','robust'),('single','robust'),
       ('robust','transfer'),('dense','transfer'),('single','transfer'),('robust','dense')]


def limits(a):
    x=np.repeat(a,REP)
    return np.percentile(x,[2.5,97.5,5])


def file_ids(a):
    ix=np.searchsorted(FRESH,a['file'])
    assert (np.array(FRESH)[ix]==a['file']).all()
    return ix


def rematch(bg):
    i=file_ids(bg)
    sl=bg['shift']!=0
    N=W@np.bincount(i[sl],minlength=6)
    cuts={}
    for m in METHODS:
        z=bg[m]
        ids=np.flatnonzero(sl&(z>=MIN_POWER))
        ids=ids[np.argsort(-z[ids])]
        counts=np.cumsum(W[:,i[ids]],axis=1)
        assert np.all(counts[:,-1]>N//600)
        cuts[m]=z[ids[np.argmax(counts>(N//600)[:,None],axis=1)]]
        assert cuts[m].min()>MIN_POWER+.05
    return cuts


def labels(bg,fl):
    idx={int(t):j for j,t in enumerate(bg['gps']) if bg['shift'][j]==0}
    out=[]
    for site in IFOS:
        with (DATA/f'{site}_O3a.csv').open() as f:
            for r in csv.DictReader(f):
                t=int(float(r['event_time']))
                if t//4096*4096 not in FRESH or float(r['ml_confidence'])<.9 or not 32<=float(r['peak_frequency'])<=400:
                    continue
                if r['ml_label'] in ('Chirp','No_Glitch','None_of_the_Above'):
                    continue
                z={k:r[k] for k in ('event_time','ifo','gravityspy_id','ml_label','ml_confidence','snr','peak_frequency')}
                out.append(dict(**z,tile=t,retained=int(t in idx),
                       **{m:int(bg[m][idx[t]]>fl[m]) if t in idx else '' for m in METHODS}))
    write(OUT/'glitches.csv',out)
    return {r['tile'] for r in out if r['retained']}


def background_rates(bg,fl,gl,mode):
    f=file_ids(bg)
    out=[];dates=[]
    sl=bg['shift']!=0
    for name,i,scale in [('slides',sl,3600.),('zero',~sl,3600.),
                          ('glitch',(~sl)&np.isin(bg['gps'],list(gl)),1.)]:
        for m in METHODS:
            z=bg[m][i]>fl[m]
            n=np.bincount(f[i],minlength=6)
            h=np.bincount(f[i],weights=z,minlength=6)
            lo,hi,_=limits((W@h)/(W@n)*scale)
            out.append(dict(mode=mode,source=name,method=m,floor=fl[m],n=len(z),
                hits=z.sum(),rate=z.mean()*scale,low=lo if mode=='fixed' else '',high=hi if mode=='fixed' else ''))
            for date,c,v in zip(FRESH,n,h):
                dates.append(dict(mode=mode,source=name,file=date,method=m,n=c,hits=int(v)))
    return out,dates


def sensitivity(tr,fl,bc,mode):
    f=file_ids(tr)
    results=[];gap=[];strata=[]
    for k in K:
        for snr in (0,8,12,20):
            ix=(tr['kind']==k)&((tr['snr']==snr) if snr else True)
            weights=W[:,f[ix]].astype(np.int16)
            n=weights.sum(1)
            live={};eff={}
            for m in METHODS:
                z=tr[m][ix]
                hit=z>fl[m]
                live[m]=hit
                vec=z[None,:]>bc[m][:,None]
                eff[m]=100*(weights*vec).sum(1)/n
                lo,hi,_=limits(eff[m])
                results.append(dict(mode=mode,kind=k,snr=snr,method=m,n=len(z),hits=hit.sum(),
                               percent=100*hit.mean(),low=lo,high=hi))
            for a,b in PAIRS:
                diff=100*(live[b].mean()-live[a].mean())
                lo,hi,q=limits(eff[b]-eff[a])
                gap.append(dict(mode=mode,kind=k,snr=snr,reference=a,method=b,n=int(ix.sum()),
                        lost=(live[a]&~live[b]).sum(),gained=(~live[a]&live[b]).sum(),
                        difference_pp=diff,low=lo,high=hi,upper_loss_95=-q))
        if mode=='fixed':
            def stats(var,label):
                for v in np.unique(var):
                    ix=(tr['kind']==k)&(var==v)
                    strata.append(dict(kind=k,axis=label,group=v,n=ix.sum(),
                               **{m:(tr[m][ix]>fl[m]).sum() for m in METHODS}))
            stats(tr['file'],'file')
            if k=='transfer':
                stats(tr['profile'],'profile')
                stats(np.where(tr['start']<6,'early','late'),'start')
                stats(np.where(tr['a']<3,'short',np.where(tr['a']<6,'medium','long')),'cycles')
    return results,gap,strata


def variability(a,fl):
    # Every variant has the same trial order, across the same physical placements.
    out=[];choices=[]
    def select(tag):
        i=a['variant']==tag
        for key in ('gps','kind','snr'):
            assert (a[key][i]==a[key][a['variant']=='all']).all()
        return i
    for m in METHODS:
        groups=[('individual',['one'+str(j) for j in range(8)])] if m in GROUP else [
             ('omit',['omit'+str(j) for j in range(8)]),('halves',['half1','half2'])]
        for label,tags in groups:
            hits=np.array([a[m][select(t)]>fl[m] for t in tags])
            central=a['kind'][select('all')]
            for k in K:
                j=central==k
                h=hits[:,j]
                ever=h.any(0)
                allhits=h.all(0)
                out.append(dict(method=m,source=label,kind=k,n=h.shape[1],variants=len(tags),
                       flipped=(ever&~allhits).sum(),always=allhits.sum(),never=(~ever).sum(),
                       min_pass=h.sum(1).min(),max_pass=h.sum(1).max()))
                for r,t in enumerate(tags):
                    choices.append(dict(method=m,kind=k,variant=t,n=h.shape[1],hits=h[r].sum()))
    write(OUT/'instability.csv',out)
    write(OUT/'variant_counts.csv',choices)


def event_table(fl):
    results=[]
    for name in ('target','test'):
        e=read(OUT/(name+'_events.csv'))
        for event in np.unique(e['event']):
            for view in ('centered','grid'):
                flag=(e['event']==event)&(e['window']==view)
                if not flag.any():continue
                for m in METHODS:
                    for label in ('one','omit','all','half'):
                        ix=flag&np.char.startswith(e['variant'],label)
                        results.append(dict(source=name,event=event,window=view,method=m,
                          variants=label,n=ix.sum(),passed=(e[m][ix]>fl[m]).sum()))
    write(OUT/'event_decisions.csv',results)


def main():
    bg=read(OUT/'test_noise.csv.gz');tr=read(OUT/'test_trials.csv.gz')
    fl=json.loads(LOCK.read_text())['floors']
    gl=labels(bg,fl)
    event_table(fl)
    variability(read(OUT/'test_stress.csv'),fl)
    combined=[[] for j in range(5)]
    for mode in ('fixed','matched'):
        cut=fl if mode=='fixed' else {k:floor(bg[k][bg['shift']!=0]) for k in METHODS}
        bc={k:np.full(len(W),t) for k,t in cut.items()} if mode=='fixed' else rematch(bg)
        tables=background_rates(bg,cut,gl,mode)+sensitivity(tr,cut,bc,mode)
        for out,rows in zip(combined,tables):
            out.extend(rows)
    for name,rows in zip(('rates','dates','sensitivity','differences','subgroups'),combined):
        write(OUT/(name+'.csv'),rows)


if __name__=='__main__':
    main()
