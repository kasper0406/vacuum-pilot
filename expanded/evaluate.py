"""Fixed cuts and retrospective rate standardization. Resample whole 4096 s pairs."""
import csv
import json
import itertools
from collections import Counter
import numpy as np
from scoring import read, write, rank, digest, hashes, LOCK, OUT, METHODS, cut, CONTRAST, PENALTY
from fresh import FRESH,DATA,IFOS
from run_fresh import SCREEN

KINDS=('log','binary','heavy','uniform')


def decisions(x,floors):
    return {k:z>floors[k] for k,z in rank(x).items()}


def glitches(noise,hit):
    tiles={int(t):j for j,t in enumerate(noise['gps']) if noise['shift'][j]==0}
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
                out.append(dict(**z,tile=t,retained=int(t in tiles),
                       **{m:int(h[tiles[t]]) if t in tiles else '' for m,h in hit.items()}))
    write("glitches.csv",out)
    return {r['tile'] for r in out if r['retained']}


def bootstrap_weights():
    # 6^6 ordered samples correspond to 462 distinct count vectors.
    counts=Counter(tuple(np.bincount(r,minlength=6)) for r in itertools.product(range(6),repeat=6))
    return np.array(list(counts)),np.array(list(counts.values()))


def files(x):
    k=np.searchsorted(FRESH,x['file'])
    assert (np.array(FRESH)[k]==x['file']).all()
    return k


def summarize(boot,repeat,values):
    a=np.repeat(boot,repeat,axis=0)
    low,high,upper=np.percentile(a,[2.5,97.5,95],axis=0)
    return dict(zip(values,zip(low,high,upper)))


def resample(noise,trial,fl):
    W,repeat=bootstrap_weights()
    ix=files(noise)
    it=files(trial)
    slides=noise['shift']!=0
    slides_count=W@np.bincount(ix[slides],minlength=6)
    floors={}
    for m,z in rank(noise).items():
        ids=np.flatnonzero(slides&(z>=SCREEN))
        ids=ids[np.argsort(-z[ids])]
        costs=np.cumsum(W[:,ix[ids]],axis=1)
        nmax=(slides_count*6)//3600
        assert np.all(costs[:,-1]>nmax)
        floors[m]=z[ids[np.argmax(costs>nmax[:,None],axis=1)]]
        assert min(floors[m])>SCREEN
    hist=[]
    for mode in ('fixed','matched'):
        for m in METHODS:
            c=np.full(len(W),fl[m]) if mode=='fixed' else floors[m]
            hist.append(dict(mode=mode,method=m,minimum=min(c),maximum=max(c)))
    write('bootstrap_floors.csv',hist)
    out={}
    scores=rank(trial)
    for k in KINDS:
        for snr in (0,8,12,20):
            j=(trial['kind']==k)&((trial['snr']==snr) if snr else True)
            weight=W[:,it[j]].astype(np.int16)
            total=weight.sum(1)
            for mode in ('fixed','matched'):
                base=None
                for m in METHODS:
                    cuts=fl[m] if mode=='fixed' else floors[m][:,None]
                    hit=scores[m][None,j]>cuts
                    if m=='base':
                        base=hit
                    delta=(weight*(hit.astype(np.int8)-base)).sum(1)/total
                    lost=(weight*(~hit&base)).sum(1)/total
                    vals=np.c_[(weight*hit).sum(1)/total,delta,-delta,lost]*100
                    out[mode,k,snr,m]=summarize(vals,repeat,('eff','gain','loss','gross_loss'))
    return out


def evaluate():
    lock=json.loads(LOCK.read_text())
    assert hashes()==lock['hashes']
    noise=read('test_noise.csv.gz')
    trial=read('test_injections.csv.gz')
    slide=noise['shift']!=0
    fixed=lock['floors']
    matched={m:cut(v[slide]) for m,v in rank(noise).items()}
    assert min(list(matched.values())+list(fixed.values()))>SCREEN
    gl=glitches(noise,decisions(noise,fixed))
    rates,files_out,trials,events,failures,subsets=[],[],[],[],[],[]
    boot=resample(noise,trial,fixed)
    for mode,floors in [('fixed',fixed),('matched',matched)]:
        hit=decisions(noise,floors)
        for label,j,scale in [('slides',slide,3600),('zero',~slide,3600),
                              ('glitch',(~slide)&np.isin(noise['gps'],list(gl)),1)]:
            for m,h in hit.items():
                rates.append(dict(mode=mode,source=label,method=m,floor=floors[m],count=j.sum(),
                            hits=h[j].sum(),value=h[j].mean()*scale))
                for gps in FRESH:
                    idx=j&(noise['file']==gps)
                    files_out.append(dict(mode=mode,source=label,method=m,file=gps,
                                     count=idx.sum(),hits=h[idx].sum()))
        hit=decisions(trial,floors)
        score=rank(trial)
        for k in KINDS:
            for snr in (0,8,12,20):
                j=(trial['kind']==k)&((trial['snr']==snr) if snr else True)
                b=hit['base'][j]
                for m,h in hit.items():
                    a=h[j]
                    ci=boot[mode,k,snr,m]
                    trials.append(dict(mode=mode,kind=k,snr=snr,method=m,count=len(a),
                        hits=a.sum(),percent=100*a.mean(),low=ci['eff'][0],high=ci['eff'][1],
                        lost=(b&~a).sum(),gained=(a&~b).sum(),loss_veto=(b&(score[m][j]<0)).sum(),
                        gain_pp=100*(a.mean()-b.mean()),gain_low=ci['gain'][0],gain_high=ci['gain'][1],
                        upper_loss95=ci['loss'][2],upper_gross_loss95=ci['gross_loss'][2]))
            if mode=='fixed':
                if k in ('binary','heavy'):
                    labels=trial['mass'] if k=='binary' else trial['heavy_mass']
                    bands=[(35,65),(65,105)] if k=='binary' else [(105,150),(150,200),(200,260)]
                else:
                    labels=trial['a']
                    bands=[(1.5,3),(3,6),(6,10)]
                for lo,hi in bands:
                    ix=(trial['kind']==k)&(labels>=lo)&(labels<hi)
                    subsets.append(dict(kind=k,lower=lo,upper=hi,n=ix.sum(),
                                    **{m:int(h[ix].sum()) for m,h in hit.items()}))
                for gps in FRESH:
                    ix=(trial['kind']==k)&(trial['file']==gps)
                    files_out.extend([dict(mode=mode,source=k,method=m,file=gps,count=ix.sum(),
                                       hits=h[ix].sum()) for m,h in hit.items()])
        for m in METHODS[1:]:
            where=np.flatnonzero((hit[m]!=hit['base'])&np.isin(trial['kind'],['log','uniform']))
            for i in where:
                failures.append(dict(mode=mode,method=m,change='gained' if hit[m][i] else 'lost',
                    reason='veto' if score[m][i]<0 else 'floor',
                    **{k:trial[k][i] for k in ('gps','kind','snr','a','beta','epoch','uniform_epoch','log',
                                              'log_net','old','mass_score','expanded','new_net','win')}))
        for source,name in [('development','target.csv'),('fresh','test_events.csv')]:
            e=read(name)
            event_hit=decisions(e,floors)
            for i,n in enumerate(e['name']):
                events.append(dict(mode=mode,source=source,name=n,
                    **{k:e[k][i] for k in ('log','log_net','old','mass_score','expanded','new_net','win')},
                    **{m:int(h[i]) for m,h in event_hit.items()}))
    for k,rows in [('rates',rates),('by_file',files_out),('trials',trials),
                   ('events',events),('log_changes',failures),('subgroups',subsets)]:
        if rows:
            write(k+'.csv',rows)
    print('Fixed',fixed,'Matched',matched,'Slides',slide.sum(),'Zero',(~slide).sum(),'Glitch tiles',len(gl))
    for r in trials:
        if r['snr']==0:
            print(*(r[k] for k in ('mode','kind','method','hits','lost','gained','gain_pp','upper_loss95')))


if __name__=="__main__":
    evaluate()
