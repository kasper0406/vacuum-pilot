"""Fix thresholds using only the early dates, evaluate unchanged on late dates."""
import csv
import gzip
import json
import hashlib
import sys
import numpy as np
from scipy.stats import rankdata
from detector import OUT, DATA, HERE, LEVELS, IFOS, CAL, TEST, save

CANDIDATE = ('binary_only','split_contrast','full_contrast')
SEARCH = ('search','full_log')
TARGET = 6.
LOCK = OUT / "thresholds.json"


def read(group, category):
    path = OUT/f"{group}_{category}.csv"
    context = path.open() if category=="events" else gzip.open(str(path)+'.gz','rt')
    with context as f:
        rows = list(csv.DictReader(f))
    return {k:np.array([r[k] for r in rows],dtype=str if k in ('kind','event') else float)
            for k in rows[0]}


def threshold(x, rate):
    if not np.isfinite(x).all():
        raise ValueError("Nonfinite calibration score")
    return float(np.sort(x)[-1-int(len(x)*rate)])


def digest():
    return {name:hashlib.sha256((HERE/name).read_bytes()).hexdigest()
            for name in ('PROTOCOL.md','detector.py','metrics.py')}


def calibrate():
    noise, inj = read("cal","noise"), read("cal","injections")
    result = dict(source=digest(), per_hour=TARGET, binary_fraction=.05,
                  slide_seconds=int((noise['shift']!=0).sum()))
    result["time"] = {m:threshold(noise[m][noise['shift']!=0],TARGET/3600) for m in SEARCH}
    result["candidate"] = {m:{str(s):threshold(inj[m][(inj['snr']==s)&(inj['kind']=='binary')],.05)
                              for s in LEVELS} for m in CANDIDATE}
    LOCK.write_text(json.dumps(result,indent=2)+"\n")
    print(LOCK.read_text())


def interval(x, block, scale=1.):
    # Condition on the frozen calibration. Each block contains both PSD partners,
    # all paired injections and every shift of that block.
    blocks,idx = np.unique(block,return_inverse=True)
    total = np.bincount(idx)
    positive = np.bincount(idx,weights=x)
    rng = np.random.default_rng(390)
    ix = rng.integers(len(blocks),size=(2000,len(blocks)))
    low,high = np.percentile(positive[ix].sum(1)/total[ix].sum(1),[2.5,97.5])
    return dict(count=len(x), hits=int(x.sum()), value=x.mean()*scale,
                low=low*scale, high=high*scale)


def auc(x,y):
    return float((rankdata(np.r_[x,y])[:len(x)].sum()-len(x)*(len(x)+1)/2)/(len(x)*len(y)))


def glitches(group,noise,cuts):
    gps = {int(t):i for i,t in enumerate(noise['gps']) if noise["shift"][i]==0}
    out = []
    for ifo in IFOS:
        with (DATA/f"{ifo}_O3a.csv").open() as f:
            for r in csv.DictReader(f):
                t = float(r["event_time"])
                if not any(start<=t<start+4096 for start in (CAL if group=='cal' else TEST)):
                    continue
                if float(r["ml_confidence"])<.9 or not 32<=float(r["peak_frequency"])<=400:
                    continue
                if r['ml_label'] in ("Chirp","No_Glitch","None_of_the_Above"):
                    continue
                row = {k:r[k] for k in ("gravityspy_id","ifo","event_time","ml_label","ml_confidence",
                                        "duration","peak_frequency","snr")}
                i = gps.get(int(t))
                row["retained"] = int(i is not None)
                for m in SEARCH:
                    row[m] = noise[m][i] if i is not None else ""
                    row[m+"_pass"] = int(noise[m][i]>cuts["time"][m]) if i is not None else ""
                out.append(row)
    save(group+"_glitches.csv",out)
    return {int(float(r['event_time'])) for r in out if r['retained']}


def evaluate():
    cuts = json.loads(LOCK.read_text())
    if cuts["source"] != digest():
        raise ValueError("Evaluation code differs from calibration")
    candidates, rates, detections, events, differences = [], [], [], [], []
    for group in ("cal","test"):
        noise, inj = read(group,"noise"),read(group,"injections")
        for d in [noise,inj]:
            assert np.isfinite(np.array([d[k] for k in SEARCH+CANDIDATE])).all()
        gl = glitches(group,noise,cuts)
        for name, flag, scale in (('slides',noise['shift']!=0,3600.),
                                  ('zero',noise['shift']==0,3600.),
                                  ('glitch',(noise['shift']==0)&np.isin(noise['gps'],list(gl)),1.)):
            for method in SEARCH:
                x = noise[method][flag]>cuts['time'][method]
                rates.append(dict(group=group,source=name,method=method,
                             **interval(x,noise["block"][flag]//128,scale)))
        for snr in LEVELS:
            log = (inj["snr"]==snr)&(inj["kind"]=="log")
            bb = (inj["snr"]==snr)&(inj["kind"]=="binary")
            np.testing.assert_array_equal(inj['gps'][bb],inj['gps'][log])
            for method in CANDIDATE:
                area = auc(inj[method][log],inj[method][bb])
                cut = cuts['candidate'][method][str(snr)]
                for kind,idx in [('log',log),('binary',bb)]:
                    candidates.append(dict(group=group,snr=snr,method=method,kind=kind,
                        auc=area,threshold=cut,
                        **interval(inj[method][idx]>cut,inj["block"][idx]//128)))
            for kind,idx in [('log',log),('binary',bb)]:
                passed = {}
                for method in SEARCH:
                    cut = cuts['time'][method]
                    passed[method] = (inj[method][idx]>cut).astype(int)
                    detections.append(dict(group=group,snr=snr,method=method,kind=kind,threshold=cut,
                                      **interval(passed[method],inj['block'][idx]//128)))
                differences.append(dict(group=group,snr=snr,kind=kind,
                             **interval(passed["search"]-passed["full_log"],inj["block"][idx]//128)))
        e = read(group,"events")
        for i,event in enumerate(e["event"]):
            events.append(dict(group=group,event=event,
                **{m:e[m][i] for m in CANDIDATE+SEARCH},
                **{m+"_pass":int(e[m][i]>cuts["time"][m]) for m in SEARCH}))
    for name,rows in [("candidate",candidates),("rates",rates),("sensitivity",detections),
                      ("paired_difference",differences),("mergers",events)]:
        save(name+".csv",rows)


if __name__=="__main__":
    {"cal":calibrate,"test":evaluate}[sys.argv[1]]()
