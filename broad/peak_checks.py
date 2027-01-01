"""Descriptive diagnostics of real peaks and shifted controls. No selection changes."""
from collections import defaultdict
import csv
import sys
import numpy as np
from inputs import SITES,DATA,RESULT
from run_search import masks
from forward import s,r,d,banks,save,read
from tables import ordered,timing,decoded
from direction import direction
from transients import peak_ns,NS


def nearby():
    groups = defaultdict(list)
    for site in SITES:
        with (DATA/(site+'_O3b.csv')).open() as f:
            for a in csv.DictReader(f):
                t = peak_ns(a)/NS
                groups[site,int(t)].append(dict(time=t,site=site,tag=a['ml_label'],id=a['gravityspy_id'],
                    confidence=float(a['ml_confidence']),frequency=float(a['peak_frequency']),snr=float(a['snr'])))
    return groups


def matches(groups,site,epoch):
    for k in range(int(epoch)-1,int(epoch)+2):
        for a in groups[site,k]:
            dt = a['time']-epoch
            if abs(dt)<=1.:
                yield dict(**a,dt_ms=dt*1000)


def trace(tile,w,b,row):
    freq = np.concatenate(b[:3])[int(float(row['shape']))]
    z = np.fft.ifft(tile[0]*freq.conj()*w,n=2*d.N,norm='forward')
    z /= np.sqrt((w*abs(freq)**2).sum(1,keepdims=True))
    t = int((3+float(row['sample'])/d.RATE)*2*d.FS)
    lag = int(float(row['delay'])*2*d.FS/d.RATE)
    np.testing.assert_allclose([abs(z[0,t])**2,abs(z[1,t+lag])**2],
            [float(row['win_H']),float(row['win_L'])],rtol=.0002)
    for offset in range(-256,257):
        yield dict(dt_ms=offset*1000/(2*d.FS),H_mag=abs(z[0,t+offset]),L_mag=abs(z[1,t+offset]))


def follow(replication=False,long=False):
    if long:
        from long_search import EXTRA
        from long_sweeps import longer
        data = [a for a in read(RESULT/'long_scan.csv.gz') if int(float(a['shape']))>=EXTRA]
        prefix = 'long_'
        b = longer()
    else:
        data = read(RESULT/('repl_pass.csv.gz' if replication else 'passing.csv.gz'))
        prefix = 'repl_' if replication else ''
        b = banks()[1]
    limit = 1 if replication or long else 5
    controls = ordered([a for a in data if int(a['shift'])])[:limit]
    real = ordered([a for a in data if not int(a['shift'])])[:limit]
    labels = nearby()
    repeats,detail,assoc,traces = [],[],[],[]
    for group,rows in [('real',real),('shift',controls)]:
        for i,row in enumerate(rows,1):
            t,u = timing(row)
            g,block = int(row['file']),int(row['block'])
            meta = dict(group=group,rank=i,H=t,L=u)
            x,blocks,_ = masks(g)
            pair = [np.array([int(row[k])-g-block-2]) for k in ('second','other')]
            tile = s.recenter(s.windows(x,block),*pair)
            ws = blocks[block]
            w = r.pool(ws)
            f,rev = direction(tile,w,b)
            neighbors = [a for site,e in zip(SITES,(t,u)) for a in matches(labels,site,e)]
            assoc.extend([dict(**meta,**a) for a in neighbors])
            if i==1:
                traces.extend([dict(**meta,**a) for a in trace(tile,w,b,row)])
            views = [('native',tile,t-int(t))]
            start = round((t-g-3.5)*d.FS)
            offsets = [start,start+int(pair[1][0]-pair[0][0])*d.FS]
            if all(block*d.FS<=a and a+d.N<=(block+64)*d.FS for a in offsets):
                mid = np.stack([x[j,a:a+d.N] for j,a in enumerate(offsets)])
                views.append(('centered',d.windows(mid)[None],.5))
            decisions = []
            for view,y,ref in views:
                for name,weights in r.variants(ws):
                    z,v = s.score(y,weights,b)
                    dt = z[0,r.INDEX['sample']]/d.RATE-ref
                    if view=='native' and name=='all':
                        assert abs(float(row['score'])-v[0])<.003
                    decisions.append(dict(**meta,view=view,noise=name,score=v[0],
                        offset_ms=dt*1000,pass_same=int(v[0]>s.FLOOR and abs(dt)<=.05)))
            repeats.extend(decisions)
            q = dict(**meta,score=row['score'],count=len(decisions),stable=sum(a['pass_same'] for a in decisions),
                forward=f[0],reverse=rev[0],ratio=f[0]/rev[0],labels=len(neighbors),
                near=sum(abs(a['dt_ms'])<=100 for a in neighbors))
            print(q,flush=True)
            detail.append(q)
    save(RESULT/(prefix+'peaks.csv'),detail)
    save(RESULT/(prefix+'replays.csv'),repeats)
    save(RESULT/(prefix+'trace.csv'),traces)
    if assoc:
        save(RESULT/(prefix+'labels.csv'),assoc)
    else:
        (RESULT/(prefix+'labels.csv')).write_text('group,rank,H,L,time,site,tag,id,confidence,frequency,snr,dt_ms\n')


if __name__=='__main__':
    follow('--replication' in sys.argv,'--long' in sys.argv)
