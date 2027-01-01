"""A separate screen of thresholded O3b Omicron triggers. No exposure inference."""
from collections import defaultdict, Counter
import csv
import json
import sys
import numpy as np
from inputs import HERE,RESULT,DATA,SITES,START,END,clean_mask,strain,digest
from forward import s,save,read

NS = 10**9
PERIOD = 60*NS
WINDOW = NS//20


def blocks(mask):
    base = (START+63)//64*64
    n = (END-base)//64
    keep = mask[base-START:base-START+64*n].reshape(-1,64).all(1)
    return set(map(int,base+64*np.flatnonzero(keep)))


def peak_ns(a):
    return int(a['peak_time'])*NS+int(a['peak_time_ns'])


def cluster(items):
    selected = []
    for row in sorted(items,key=lambda q:(-q['snr'],q['ns'],q['id'])):
        if all(abs(row['ns']-a['ns'])>NS//10 for a in selected):
            selected.append(row)
    return selected


def channels(site,live):
    name = site+'_O3b.csv'
    if digest(DATA/name)!=json.loads((HERE/'labels.json').read_text())[name]:
        raise ValueError(name)
    count = Counter()
    groups = defaultdict(list)
    by_day = Counter()
    with (DATA/name).open() as f:
        for a in csv.DictReader(f):
            count['listed'] += 1
            q = peak_ns(a)
            block = q//(64*NS)*64
            by_day[q//(86400*NS)] += 1
            if block not in live or not 2*NS<=q-block*NS<62*NS:
                continue
            count['live'] += 1
            snr = float(a['snr'])
            freq = float(a['peak_frequency'])
            if snr<=7.5 or not 32<=freq<=400:
                continue
            count['band'] += 1
            groups[block].append(dict(ns=q,snr=snr,freq=freq,tag=a['ml_label'],
                                      confidence=float(a['ml_confidence']),id=a['gravityspy_id']))
    selected = {i:cluster(x) for i,x in groups.items()}
    count['clustered'] = sum(map(len,selected.values()))
    days = {i//86400 for i in live}
    count['live_gps_days'] = len(days)
    count['gps_days_with_records'] = sum(by_day[g]>0 for g in days)
    return selected,dict(site=site,**count)


def pair(h,l,block):
    a = h['ns']-(block+2)*NS
    b = l['ns']-(block+2)*NS
    k = ((b-a+NS//2)//NS)%60
    if k!=0 and not 8<=k<=52:
        return None
    delay = (b-k*NS)%PERIOD-a
    if abs(delay)>WINDOW or not .5<=l['freq']/h['freq']<=2.:
        return None
    return dict(block=block,shift=k,score=min(h['snr'],l['snr']),lag_ms=delay/1e6,
        **{'H_'+key:v for key,v in h.items()},**{'L_'+key:v for key,v in l.items()})


def run():
    live = blocks(clean_mask())
    (h,hc),(l,lc) = [channels(site,live) for site in SITES]
    print('quality mask',len(live)*60,'s',hc,lc)
    save(RESULT/'catalog_inputs.csv',[hc,lc])
    hits = []
    for i in sorted(h.keys()&l.keys()):
        for a in h[i]:
            for b in l[i]:
                t = pair(a,b,i)
                if t is not None:
                    hits.append(t)
    hits.sort(key=lambda t:(-t['score'],t['H_ns'],t['L_ns']))
    table = []
    for k in s.SHIFTS:
        rows = [a for a in hits if a['shift']==k]
        table.append(dict(shift=k,mask_seconds=len(live)*60,hits=len(rows),
                          maximum=rows[0]['score'] if rows else 0.))
    save(RESULT/'catalog_shifts.csv',table)
    save(RESULT/'catalog_pairs.csv.gz',hits)
    zero = [a for a in hits if a['shift']==0]
    save(RESULT/'catalog_real.csv',zero)
    print(table[0],sum(a['maximum']>=table[0]['maximum'] for a in table[1:]),'shifts >= max')
    print('total shifted pairs',len(hits)-len(zero))
    for a in zero[:8]:
        print(a['H_ns']/NS,a['L_ns']/NS,a['score'],a['H_tag'],a['L_tag'])


def follow_dates():
    rows = read(RESULT/'catalog_real.csv')[:8]
    return sorted({int(a['block'])//4096*4096 for a in rows})


if __name__=='__main__':
    if '--fetch' in sys.argv:
        strain(follow_dates(),'follow_strain',workers=4)
    else:
        run()
