"""Aggregate survey outputs with bounded memory. Run without --collect for offline use."""
import csv
import gzip
import io
import json
import sys
from collections import defaultdict, Counter
import numpy as np
from sample import RESULT,manifest,BROAD
from stream import read_pair
from forward import s,r,d,read,save,bound
from engine import ORIGINAL,SAMPLES
from tables import decoded,timing,ordered
from long_search import EXTRA,GRID

COMPACT = ('file','second','shift','score','shape','sample','delay')
CUT = 25.


def secondary(a):
    return (float(a['score'])>CUT and float(a['score'])==float(a['R'])
            and float(a['forward'])>=1.5*float(a['reverse']))


def summary_shape(a):
    i = int(float(a['shape']))
    if i<EXTRA:
        return decoded(i)
    p,cycles = GRID[i-EXTRA]
    return ('long',p,cycles,0.)


def collect():
    records = manifest()['survey']
    small = RESULT/'passing.csv.gz'
    temp = small.with_suffix('.tmp')
    hashes,live,detail,trials,positions = {},[],[],[],[]
    with temp.open('wb') as f, gzip.GzipFile(filename='',fileobj=f,mode='wb',mtime=0) as compressed, \
            io.TextIOWrapper(compressed,encoding='utf-8',newline='') as out:
        writer = csv.DictWriter(out,fieldnames=COMPACT,lineterminator='\n')
        writer.writeheader()
        for g,_ in records:
            pair = read_pair(g)
            assert pair['stage']=='survey'
            a = pair['live']
            assert a['file']==g
            hashes.update(pair['hashes'])
            live.append(a)
            positions.extend(pair['placements'])
            trials.extend(pair['trials'])
            for row in pair['passing']:
                writer.writerow({k:row[k] for k in COMPACT})
                if row['shift']==0 or row['score']>CUT:
                    row.setdefault('forward','')
                    row.setdefault('reverse','')
                    detail.append(row)
    temp.replace(small)
    (RESULT/'survey_hashes.json').write_text(json.dumps(hashes,indent=2)+'\n')
    for key,rows in [('live.csv',live),('placements.csv',positions),('trials.csv.gz',trials),
                     ('detail.csv.gz',detail)]:
        save(RESULT/key,rows)


def rates(live,n):
    total = sum(live.values())
    count = SAMPLES['survey']
    w = {g:t/total/count for g,t in live.items()}
    margin = np.sqrt(.5*np.log(20)*count*sum(q*q for q in w.values()))
    days,upper = total/86400,bound(n)
    groups = defaultdict(list)
    for a in read(RESULT/'trials.csv.gz'):
        groups[a['kind'],float(a['level'])].append(a)
    results = []
    for (kind,level),rows in sorted(groups.items()):
        assert Counter(int(t['file']) for t in rows)=={g:count for g in live}
        hit = np.array([float(t['pre302'])<=CUT<float(t['score302']) and
                        abs(float(t['offset302']))<=.05 for t in rows])
        weights = np.array([w[int(t['file'])] for t in rows])
        eps = float(weights@hit)
        low = max(0.,eps-margin)
        limit = upper/days/low if low else np.inf
        results.append(dict(kind=kind,level=level,trials=len(rows),hits=int(hit.sum()),
                            preexisting=sum(float(t['pre302'])>CUT for t in rows),
                            recovery=eps,lower95=low,count=n,mu95=upper,days=days,upper90_day=limit))
    save(RESULT/'limits.csv',results)


def enter(rows,real,control,tag):
    selected = []
    for group,data in (('real',real),('shifted',control)):
        for j,t in enumerate(ordered(data)[:5],1):
            h,l = timing(t)
            q = float(t['score'])
            name,p,a,beta = summary_shape(t)
            ge = sum(v[tag]>=q for v in rows[1:])
            selected.append(dict(group=group,rank=j,file=t['file'],second=t['second'],shift=t['shift'],H=h,L=l,
                            delay_ms=float(t['delay'])*1000/d.RATE,shape=name,p=p,a=a,beta=beta,
                            score=q,shifts_ge=ge,rank_fraction=(1+ge)/len(rows) if group=='real' else ''))
    if selected:
        save(RESULT/('peaks.csv' if tag=='maximum' else 'selected_peaks.csv'),selected)


def report():
    live = {int(a['file']):int(a['live']) for a in read(RESULT/'live.csv')}
    assert list(live)==[g for g,_ in manifest()['survey']]
    seconds = sum(live.values())
    maxima = {k:0. for k in ORIGINAL}
    calibration = next(float(t['threshold']) for t in read(RESULT/'validation_rates.csv')
                       if t['mode']=='calibrated' and t['shapes']=='302')
    calibrated = Counter()
    counts = Counter()
    byfile = defaultdict(Counter)
    with gzip.open(RESULT/'passing.csv.gz','rt') as f:
        for a in csv.DictReader(f):
            k = int(a['shift'])
            q = float(a['score'])
            g = int(a['file'])
            maxima[k] = max(maxima[k],q)
            counts[k] += 1
            if q>calibration:
                calibrated[k] += 1
            byfile[g]['shift' if k else 'real'] += 1
    details = read(RESULT/'detail.csv.gz')
    real = ordered([a for a in details if int(a['shift'])==0])
    bg = ordered([a for a in details if int(a['shift'])!=0])
    assert len(real)==counts[0] and len(bg)>=5
    save(RESULT/'real.csv',real)
    high,subset = defaultdict(list),defaultdict(list)
    file_hits = defaultdict(Counter)
    for a in details:
        if float(a['score'])>CUT:
            k = int(a['shift'])
            file_hits[int(a['file'])]['shift' if k else 'real'] += 1
            high[k].append(a)
            if secondary(a):
                subset[k].append(a)
    rows = []
    for k in ORIGINAL:
        rows.append(dict(shift=k,seconds=seconds,n=counts[k],per_hour=counts[k]*3600/seconds,
                         calibrated=calibrated[k],maximum=maxima[k],above25=len(high[k]),selected=len(subset[k]),
                         selected_maximum=max((float(a['score']) for a in subset[k]),default=0.)))
    save(RESULT/'shifts.csv',rows)
    save(RESULT/'file_counts.csv',[dict(file=g,seconds=v,real=byfile[g]['real'],shifted=byfile[g]['shift'],
         real_high=file_hits[g]['real'],shifted_high=file_hits[g]['shift']) for g,v in live.items()])
    enter(rows,real,bg,'maximum')
    enter(rows,subset[0],[t for k in ORIGINAL[1:] for t in subset[k]],'selected_maximum')
    rates(live,len(high[0]))
    print('survey',seconds,'seconds',seconds/86400,'days')
    for col in ('n','calibrated','above25','maximum','selected','selected_maximum'):
        values = np.array([a[col] for a in rows])
        print(col,values[0],'shift mean',values[1:].mean(),'range',values[1:].min(),values[1:].max(),
              'equal or higher',sum(values[1:]>=values[0]))


if __name__=='__main__':
    if '--collect' in sys.argv:
        collect()
    report()
