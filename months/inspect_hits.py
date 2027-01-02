"""Diagnostic replays for the five leading real and shifted matches in each stream."""
import json
from pathlib import Path
import numpy as np
from sample import CACHE,RESULT,BROAD,inputs
from engine import load,s,r,d,longer
from forward import read,save
from summarize_survey import secondary
from peak_checks import nearby,matches,trace
from tables import timing,ordered
from direction import direction

SCRATCH = CACHE/'snapshots'


def snapshot(g,i):
    return SCRATCH/f'{g}-{i}.npz'


def retain(g,high,results):
    # A global top-five peak must also be in the top five when its file arrives.
    # Retain short blocks, never use these rankings to stop or change the search.
    chosen = set()
    for shifted in (False,True):
        group = [a for a in results if bool(int(a['shift']))==shifted]
        for extra in (False,True):
            key = shifted,extra
            choices = [a for a in group if not extra or secondary(a)]
            high[key] = ordered(high.get(key,[])+choices)[:5]
            chosen.update(int(a['block']) for a in high[key] if int(a['file'])==g)
    if chosen:
        SCRATCH.mkdir(parents=True,exist_ok=True)
        x,blocks,_ = load(g)
        for i in chosen:
            p = snapshot(g,i)
            tmp = p.with_suffix('.tmp')
            with tmp.open('wb') as f:
                np.savez(f,x=x[:,i*d.FS:(i+64)*d.FS],ws=np.stack(blocks[i]))
            tmp.replace(p)


def analyze(all_real=False):
    for k,h in json.loads((BROAD/'labels.json').read_text()).items():
        if inputs.digest(inputs.DATA/k)!=h:
            raise ValueError(k)
    cat = nearby()
    detail = {(a['second'],a['shift']):a for a in read(RESULT/'detail.csv.gz')}
    b = longer()
    summary,labels,records,traces = [],[],[],[]
    streams = [('primary','peaks.csv'),('direction','selected_peaks.csv')]
    if all_real:
        streams = [('all','tail_real.csv')]
    for name,p in streams:
        if not (RESULT/p).exists():
            continue
        for a in read(RESULT/p):
            row = detail[a['second'],a['shift']]
            g,i = int(a['file']),int(row['block'])
            h,l = timing(row)
            meta = dict(sample=name,group=a['group'],rank=a['rank'],H=h,L=l)
            if not snapshot(g,i).exists():
                retain(g,{},[row])
            with np.load(snapshot(g,i)) as stored:
                x,ws = stored['x'],list(stored['ws'])
            idx = [np.array([int(row[k])-g-i-2]) for k in ('second','other')]
            tile = s.recenter(s.windows(x,0),*idx)
            w = r.pool(ws)
            f,v = direction(tile,w,b)
            if row['forward']:
                np.testing.assert_allclose([float(row['forward']),float(row['reverse'])],[f[0],v[0]],rtol=.00005)
            near = [z for site,when in [('H1',h),('L1',l)] for z in matches(cat,site,when)]
            labels.extend(dict(**meta,**j) for j in near)
            traces.extend(dict(**meta,**j) for j in trace(tile,w,b,row))
            views = [('native',tile,h-int(h))]
            start = round((h-g-i-3.5)*d.FS)
            offsets = [start,start+int(idx[1][0]-idx[0][0])*d.FS]
            if all(0<=j and j+d.N<=64*d.FS for j in offsets):
                mid = np.stack([x[k,j:j+d.N] for k,j in enumerate(offsets)])
                views.append(('centered',d.windows(mid)[None],.5))
            decisions = []
            for view,y,ref in views:
                for variant,weights in r.variants(ws):
                    z,q = s.score(y,weights,b)
                    dt = z[0,r.INDEX['sample']]/d.RATE-ref
                    if view=='native' and variant=='all':
                        np.testing.assert_allclose(float(row['score']),q[0],rtol=.00005,atol=.003)
                    decisions.append(dict(**meta,view=view,noise=variant,score=q[0],offset_ms=dt*1000,
                                          stable=int(q[0]>s.FLOOR and abs(dt)<=.05)))
            records.extend(decisions)
            summary.append(dict(**meta,score=row['score'],count=len(decisions),stable=sum(z['stable'] for z in decisions),
                         forward=f[0],reverse=v[0],ratio=f[0]/v[0],labels=len(near),
                         within100ms=sum(abs(j['dt_ms'])<=100 for j in near)))
    if all_real:
        save(RESULT/'tail_diagnostics.csv',summary)
        save(RESULT/'tail_replays.csv',records)
        return
    save(RESULT/'diagnostics.csv',summary)
    save(RESULT/'replays.csv',records)
    save(RESULT/'traces.csv',traces)
    if labels:
        save(RESULT/'labels.csv',labels)
    else:
        (RESULT/'labels.csv').write_text('sample,group,rank,H,L,time,site,tag,id,confidence,frequency,snr,dt_ms\n')


if __name__=='__main__':
    analyze()
