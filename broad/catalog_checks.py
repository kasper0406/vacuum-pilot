"""Catalog follow-up and an empirical check on selection using known mergers."""
from collections import Counter,defaultdict
import csv
import json
import numpy as np
from inputs import DATA,RESULT,START,END,SITES,clean_mask,mask
from forward import s,r,d,banks,save,read
from run_search import masks
from transients import peak_ns,NS,blocks,cluster,pair
from direction import direction


def known():
    # Exploratory positive controls. Remove the catalog-time veto only.
    valid = blocks(mask())
    main = blocks(clean_mask())
    catalog = json.loads((DATA/'gwtc3.json').read_text())['events']
    by_sec = {site:defaultdict(list) for site in SITES}
    hours = {site:Counter() for site in SITES}
    for site in SITES:
        with (DATA/(site+'_O3b.csv')).open() as f:
            for a in csv.DictReader(f):
                t = peak_ns(a)
                hours[site][t//NS//3600] += 1
                by_sec[site][t//NS].append(dict(ns=t,snr=float(a['snr']),
                    freq=float(a['peak_frequency']),id=a['gravityspy_id']))
    days = []
    for day in sorted({i//86400 for i in main}):
        days.append(dict(gps_day=day,mask_seconds=60*sum(i//86400==day for i in main),
                         **{k:sum(v[day*24+h] for h in range(24)) for k,v in hours.items()}))
    save(RESULT/'catalog_days.csv',days)
    print('Mask seconds on days with no site entries',sum(a['mask_seconds'] for a in days if not (a['H1'] and a['L1'])))
    records = []
    for a in catalog.values():
        t = float(a['GPS'])
        i = int(t)//64*64
        eligible = i in valid and 2<=t-i<62
        event = dict(name=a['commonName'],gps=t,network_snr=a['network_matched_filter_snr'],
                     eligible=int(eligible))
        both = []
        for site in SITES:
            triggers = [v for j in range(int(t)-1,int(t)+2) for v in by_sec[site][j] if abs(v['ns']/NS-t)<=.5]
            event[site+'_near'] = len(triggers)
            band = [v for v in triggers if v['snr']>7.5 and 32<=v['freq']<=400 and 2<=v['ns']/NS-i<62]
            event[site+'_band'] = len(band)
            both.append(cluster(band))
        matches = [p for h in both[0] for l in both[1] if (p:=pair(h,l,i)) and p['shift']==0]
        event['local_match'] = int(bool(matches))
        records.append(event)
    save(RESULT/'merger_controls.csv',records)
    group = [a for a in records if a['eligible']]
    print('known',len(records),'eligible',len(group),'near both',sum(bool(a['H1_near'] and a['L1_near']) for a in group),
          'local catalog match',sum(a['local_match'] for a in group))


def follow():
    rows = read(RESULT/'catalog_real.csv')[:8]
    table = []
    for row in rows:
        t = int(row['H_ns'])/NS
        block = int(row['block'])
        g = block//4096*4096
        x,psds,_ = masks(g)
        i = block-g
        offset = round((t-g-3.5)*d.FS)
        entry = dict(H=t,L=int(row['L_ns'])/NS,lag_ms=row['lag_ms'],min_snr=row['score'],
            H_label=row['H_tag'],L_label=row['L_tag'],status='unavailable',
            soft='',raw_R='',A='',binary='',shape='',offset_ms='',forward='',reverse='')
        if i in psds and 0<=offset<=x.shape[1]-d.N and 3.5<=t-block<=59.5:
            b = banks()[1]
            w = r.pool(psds[i])
            tile = d.windows(x[:,offset:offset+d.N])[None]
            f,v = s.score(tile,w,b)
            forward,reverse = direction(tile,w,b)
            z = dict(zip(r.FIELDS,f[0]))
            entry.update(status='checked',soft=v[0],raw_R=z['R'],A=z['A'],
                         binary=z['binary'],shape=int(z['shape']),
                         offset_ms=1000*(z['sample']/d.RATE-.5),forward=forward[0],reverse=reverse[0])
        table.append(entry)
        print(entry)
    save(RESULT/'catalog_followup.csv',table)


if __name__=='__main__':
    known()
    follow()
