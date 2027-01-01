"""Exploratory drop-in replacement of only the 36 added simulation templates.
Evaluation dates are reused. No part of this comparison enters the primary analysis.
"""
from concurrent.futures import ProcessPoolExecutor
from study import *
from surrogate import power_law,exponent
from metrics_run import W,REP,rematch,limits,file_ids


def analytic_bank():
    b=bank()
    table=read(OUT/'templates.csv')
    b[1]=np.stack([power_law(exponent(t,a,35,350),a) for t,a in zip(table['duration'],table['a'])])
    return b


def worker(gps):
    b=analytic_bank()
    cs=profiles()
    x,good,known,clean,psds=from_file(gps)
    noise=[];trials=[];events_out=[]
    for block in range(0,4096,64):
        ids=reference(psds,block)
        if ids is None:continue
        ws=[psds[i] for i in ids]
        w=pool(ws)
        base=gps+block
        if gps not in CAL:
            for name,t in known.items():
                if not base<=t<base+64:continue
                y=events(x,good,gps,t)
                if y is None:continue
                z=score(y,w,b)
                for i,r in enumerate(decision(z,'transfer')):
                    events_out.append(dict(event=name,window=['centered','grid'][i],analytic=r))
        if gps==d.TEST[0]:continue
        starts=block+np.arange(0,60,4)
        live=np.array([clean[i:i+8].all() for i in starts])
        if not live.any():continue
        buf=d.windows(np.stack([x[:,i*d.FS:i*d.FS+d.N] for i in starts]))
        pairs=noise_pairs(buf,live)
        bg=background(buf,w,b,live,pairs,False)
        for (i,j,tile),r in zip(pairs,bg):
            noise.append(dict(file=gps,gps=gps+starts[i]+2+tile,shift=starts[j]-starts[i],
                              robust=r[1],dense=r[3],analytic=r[2]))
        if gps in CAL:continue
        y,pars=make_trials(buf,ws[0],live,cs,SEED+base)
        z=score(y,w,b)
        ranks=np.stack([decision(z,m) for m in OTHER],axis=1)
        for p,r in zip(pars,ranks):
            trials.append(dict(file=gps,gps=gps+starts[p['buffer']]+3,kind=p['kind'],
                               robust=r[1],dense=r[3],analytic=r[2]))
    print(gps,len(noise),len(trials),flush=True)
    return noise,trials,events_out


def pair(name):
    old=read(OUT/(name+'.csv.gz'))
    new=read(OUT/('analytic_'+name+'.csv.gz'))
    for k in ('gps','file','shift','kind','robust','dense'):
        if k not in new:continue
        if k in ('robust','dense') and name.endswith('noise'):
            # Changing which tiles require rescoring changes FFT batch boundaries.
            # Bound single-precision roundoff and require identical decisions.
            np.testing.assert_allclose(new[k],old[k],atol=1.e-5,rtol=0.)
            for r in csv.DictReader((OUT/'rates.csv').read_text().splitlines()):
                if r['method']==k and r['source']=='slides':
                    t=float(r['floor'])
                    np.testing.assert_array_equal(new[k]>t,old[k]>t)
        else:
            np.testing.assert_array_equal(new[k],old[k])
    old['analytic']=new['analytic']
    return old


def summary():
    cal=pair('cal_noise');bg=pair('test_noise');tr=pair('test_trials')
    ev=read(OUT/'analytic_events.csv')
    with (OUT/'glitches.csv').open() as f:
        labels={int(r['tile']) for r in csv.DictReader(f) if r['retained']=='1'}
    fs=file_ids(tr)
    results=[]
    for mode,c in [('fixed',cal),('matched',bg)]:
        sl=bg['shift']!=0
        cut={m:floor(c[m][c['shift']!=0]) for m in ('analytic','transfer')}
        bs={m:np.full(len(W),t) for m,t in cut.items()}
        if mode=='matched':
            bs['transfer']=rematch(bg)['transfer']
            bs['analytic']=rematch(dict(bg,transfer=bg['analytic']))['transfer']
        for k in ('slides','zero','glitch','events','target',*KINDS):
            lo=hi=lost=gained=oldcount=''
            if k in KINDS:
                sel=tr['kind']==k
                x=tr['analytic'][sel];ref=tr['transfer'][sel]
                weights=W[:,fs[sel]]
                def boot(y,m):
                    return (weights*(y[None,:]>bs[m][:,None])).sum(1)/weights.sum(1)
                lo,hi,_=limits(100*(boot(x,'analytic')-boot(ref,'transfer')))
                old=ref>cut['transfer']
                oldcount=old.sum()
                lost=(old&(x<=cut['analytic'])).sum()
                gained=(~old&(x>cut['analytic'])).sum()
            elif k in ('events','target'):
                x=ev['analytic'][(ev['window']=='centered')&((ev['event']=='GW190706_222641')==(k=='target'))]
            else:
                x=bg['analytic'][{'slides':sl,'zero':~sl,'glitch':~sl&np.isin(bg['gps'],list(labels))}[k]]
            results.append(dict(mode=mode,kind=k,floor=cut['analytic'],n=len(x),hits=(x>cut['analytic']).sum(),
                                clock_hits=oldcount,lost=lost,gained=gained,low_diff_pp=lo,high_diff_pp=hi))
    write(OUT/'analytic_summary.csv',results)


def run():
    verify('cal',CAL);verify('test',FRESH);verify('target',(d.TEST[0],))
    with ProcessPoolExecutor(2) as pool:
        events_out=[]
        for prefix,dates in [('cal',CAL),('test',(*FRESH,d.TEST[0]))]:
            noise=[];trials=[]
            for n,t,e in pool.map(worker,dates):
                noise.extend(n);trials.extend(t);events_out.extend(e)
            write(OUT/('analytic_'+prefix+'_noise.csv.gz'),noise)
            if trials:write(OUT/'analytic_test_trials.csv.gz',trials)
        write(OUT/'analytic_events.csv',events_out)
    summary()


if __name__=='__main__':
    run()
