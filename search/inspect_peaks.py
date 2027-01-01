"""Descriptive follow-up of the five highest real coincidences and shifted controls."""
import csv
from collections import defaultdict
import numpy as np
from survey import CACHE,OUT,DATES,d,r,save,read,masks,windows,recenter,score,FLOOR
from analysis import ordered,timing


def labels():
    grouped = defaultdict(list)
    for site in r.IFOS:
        with (CACHE/f'{site}_O3a.csv').open() as f:
            for a in csv.DictReader(f):
                t = float(a['event_time'])
                if int(t)//4096*4096 in DATES:
                    grouped[site,int(t)].append(a)
    return grouped


def associations(grouped,site,t):
    near = [a for k in range(int(t)-1,int(t)+2) for a in grouped[site,k]
            if abs(float(a['event_time'])-t)<=1]
    near.sort(key=lambda a:abs(float(a['event_time'])-t))
    for a in near:
        eligible = (float(a['ml_confidence'])>=.9 and 32<=float(a['peak_frequency'])<=400 and
                    a['ml_label'] not in ('Chirp','No_Glitch','None_of_the_Above'))
        yield dict(site=site,offset_ms=1000*(float(a['event_time'])-t),
                   eligible=int(eligible),**{k:a[k] for k in
                   ('event_time','gravityspy_id','ml_label','ml_confidence','snr','peak_frequency')})


def targets(rows):
    for group in ('real','shift'):
        subset = ordered([a for a in rows if (int(a['shift'])==0)==(group=='real')])
        for i,row in enumerate(subset[:5],1):
            yield group,i,row


def run():
    data = read(OUT/'noise.csv.gz')
    grouped = labels()
    b = r.banks()
    replays = []
    matches = []
    checks = []
    for group,rank,row in targets(data):
        g = int(row['file'])
        i = int(row['block'])
        t,u = timing(row)
        meta = dict(group=group,rank=rank,H=t,L=u)
        x,blocks,_ = masks(g)
        h,l = [np.array([int(row[k])-g-i-2]) for k in ('second','other')]
        tile = recenter(windows(x,i),h,l)
        # Recenter the winning H peak in an independent window, using the
        # corresponding unlagged L reference. Keep 8 s inside the file.
        hh = t-g
        offset = int(l[0]-h[0])
        base = round((hh-3.5)*d.FS)
        starts = [base,base+offset*d.FS]
        views = [('native',tile,(t-int(t)))]
        if all(i*d.FS<=a and a+d.N<=(i+64)*d.FS for a in starts):
            centered = np.stack([x[j,a:a+d.N] for j,a in enumerate(starts)])
            views.append(('center',d.windows(centered)[None],.5))
        for site,arrival in zip(r.IFOS,(t,u)):
            for label in associations(grouped,site,arrival):
                matches.append(dict(**meta,**label))
        for view,y,ref in views:
            for name,w in r.variants(blocks[i]):
                z,v = score(y,w,b)
                err = z[0,r.INDEX['sample']]/d.RATE-ref
                if view=='native' and name=='all':
                    assert abs(v[0]-float(row['score']))<.003
                replays.append(dict(**meta,view=view,estimate=name,score=v[0],
                    shape=int(z[0,r.INDEX['shape']]),offset_ms=err*1000,
                    passed=int(v[0]>FLOOR),same_peak=int(v[0]>FLOOR and abs(err)<=.05)))
        res = [a for a in replays if a['group']==group and a['rank']==rank]
        hits = [a for a in matches if a['group']==group and a['rank']==rank]
        checks.append(dict(**meta,score=row['score'],replays=len(res),
            passed=sum(a['passed'] for a in res),same=sum(a['same_peak'] for a in res),
            omit=sum(a['same_peak'] for a in res if a['view']=='native' and a['estimate'].startswith('omit')),
            single=sum(a['same_peak'] for a in res if a['view']=='native' and a['estimate'].startswith('one')),
            split=sum(a['same_peak'] for a in res if a['view']=='native' and a['estimate'].startswith('half')),
            labels_1s=len(hits),nearby=sum(abs(a['offset_ms'])<=100 and a['eligible'] for a in hits)))
        print(checks[-1],flush=True)
    save(OUT/'replays.csv',replays)
    save(OUT/'stability.csv',checks)
    if matches:
        save(OUT/'associations.csv',matches)
    else:
        (OUT/'associations.csv').write_text('group,rank,H,L,site,offset_ms,eligible,event_time,gravityspy_id,ml_label,ml_confidence,snr,peak_frequency\n')


if __name__ == '__main__':
    run()
