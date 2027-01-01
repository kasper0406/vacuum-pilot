"""Fresh GPS blocks to check the exploratory joint rule against the original split search."""
import csv
import hashlib
import json
import sys
import numpy as np
from concurrent.futures import ThreadPoolExecutor
from fetch import DATA, IFOS, HERE, download
from detector import OUT, LEVELS, records, bank, save
from metrics import read, digest, interval, LOCK

# One per month, with merger and Gravity Spy coverage, no GPS overlap with prior data.
FILES = (1248239616,1249849344,1253752832)
CUTS = {'search':10.35257671880738, 'full_log':15.947624206542969,
        'contrast':1.2008304595947266, 'power':15.528522491455078}


def getdata():
    files = []
    for s in FILES:
        for d in IFOS:
            name = f"{d[0]}-{d}_GWOSC_O3a_4KHZ_R1-{s}-4096.hdf5"
            files.append((name, f"https://gwosc.org/archive/data/O3a_4KHZ_R1/{s//1048576*1048576}/{name}"))
    with ThreadPoolExecutor(3) as pool:
        hashes = dict(pool.map(download, files))
    path = HERE/"confirm_inputs.json"
    if path.exists() and hashes != json.loads(path.read_text()):
        raise ValueError("Confirm input hashes changed")
    if not path.exists():
        path.write_text(json.dumps(hashes,indent=2)+"\n")


def apply(d):
    return {'search':d['search']>CUTS['search'], 'full_log':d['full_log']>CUTS['full_log'],
            'joint':(d['full_log']>CUTS['power'])&(d['full_contrast']>CUTS['contrast'])}


def run():
    assert digest()==json.loads(LOCK.read_text())['source']
    combined = {"noise":[], "injections":[], "events":[]}
    templates = bank()
    for gps in FILES:
        sample = records(gps,templates)
        print(gps,{k:len(v) for k,v in sample.items()},flush=True)
        for k in combined:
            combined[k].extend(sample[k])
    for k,v in combined.items():
        save(f"confirm_{k}.csv" + ("" if k=="events" else ".gz"),v)


def evaluate():
    data, noise, events = (read("confirm", c) for c in ("injections","noise","events"))
    rates, probes, differences, real, rows = [], [], [], [], []
    zero = noise["shift"]==0
    idx = {int(noise['gps'][i]):i for i in np.flatnonzero(zero)}
    flags = apply(noise)
    for d in IFOS:
        with (DATA/f"{d}_O3a.csv").open() as f:
            for r in csv.DictReader(f):
                t = int(float(r["event_time"]))
                if t//4096*4096 not in FILES or float(r["ml_confidence"])<.9 or not 32<=float(r["peak_frequency"])<=400:
                    continue
                if r['ml_label'] in ("Chirp","No_Glitch","None_of_the_Above"):
                    continue
                row = {k:r[k] for k in ("gravityspy_id","ifo","event_time","ml_label","ml_confidence",
                                        "duration","peak_frequency","snr")}
                rows.append(dict(**row,retained=int(t in idx),
                    **{k+"_pass":int(v[idx[t]]) if t in idx else "" for k,v in flags.items()}))
    save('confirm_glitches.csv',rows)
    gl = {int(float(r['event_time'])) for r in rows if r['retained']}
    for method,hit in flags.items():
        for label,flag,scale in [('zero',zero,3600),('slides',~zero,3600),
                                 ('glitch',zero&np.isin(noise["gps"],list(gl)),1)]:
            rates.append(dict(method=method,source=label,
                         **interval(hit[flag],noise['block'][flag]//128,scale)))
    for i,ev in enumerate(events['event']):
        real.append(dict(event=ev,**{k+"_pass":int(v[i]) for k,v in apply(events).items()}))
    for s in LEVELS:
        log = (data['snr']==s)&(data['kind']=='log')
        bbh = (data['snr']==s)&(data['kind']=='binary')
        np.testing.assert_array_equal(data['gps'][log], data['gps'][bbh])
        for method,hit in apply(data).items():
            differences.append(dict(method=method,snr=s,
                 **interval(hit[log].astype(int)-hit[bbh],data['block'][log]//128,100)))
            for label,flag in [('log',log),('binary',bbh)]:
                probes.append(dict(method=method,kind=label,snr=s,
                             **interval(hit[flag],data['block'][flag]//128)))
    for name,rows in [('family_gap_pp',differences),('rates',rates),('trials',probes),('mergers',real)]:
        save('confirm_'+name+'.csv',rows)


if __name__=="__main__":
    {"get":getdata,"run":run,"evaluate":evaluate}[sys.argv[1]]()
