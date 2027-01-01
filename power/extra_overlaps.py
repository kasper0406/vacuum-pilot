"""Repair of the confirmation label selection only. Leave locked analysis files intact.
confirm_soft assigned FILES to an imported function after a wildcard import. Here
the module is identified unambiguously, and only the paired overlap trials are added.
"""
import csv
import gzip
import json
from concurrent.futures import ProcessPoolExecutor
from unittest.mock import patch
from extra_pairs import EXTRA
from confirm_soft import frozen,CONF
import experiment as ex
from experiment import DATA,ROOT,OUT,d,from_file,banks,profiles,reference,pool,np,trials,digest,write


def run_file(gps):
    with patch.object(ex,'FILES',tuple(EXTRA)):
        labels=ex.labels_map(ex.getlabels())
    assert any(gps<=t<gps+4096 for t in labels)
    x,good,known,clean,psds=from_file(gps)
    b=banks();cs=profiles()
    regular=[];overlap=[]
    for block in range(0,4096,64):
        ids=reference(psds,block)
        if ids is None:continue
        ws=[psds[i] for i in ids]
        starts=block+np.arange(0,60,4)
        live=np.array([clean[i:i+8].all() for i in starts])
        if not live.any():continue
        buf=d.windows(np.stack([x[:,i*d.FS:i*d.FS+d.N] for i in starts]))
        a,both=trials(buf,live,ws[0],pool(ws),b,cs,dict(file=gps,block=gps+block),starts,labels)
        regular.extend(a);overlap.extend(both)
    print(gps,len(regular),len(overlap),flush=True)
    return regular,overlap


def main():
    assert frozen()==json.loads(CONF.read_text())['source']
    for f,h in json.loads((ROOT/'extra.json').read_text()).items():assert digest(DATA/f)==h
    with patch.object(ex,'FILES',tuple(EXTRA)):
        labels=ex.getlabels()
    assert {q['tile']//4096*4096 for q in labels}==set(EXTRA)
    before=digest(OUT/'extra_trials.csv.gz')
    with gzip.open(OUT/'extra_trials.csv.gz','rt') as f:original=list(csv.DictReader(f))
    regular=[];overlap=[]
    with ProcessPoolExecutor(2) as pool:
        for a,b in pool.map(run_file,EXTRA):
            regular.extend(a);overlap.extend(b)
    assert len(regular)==len(original) and overlap
    for new,old in zip(regular,original):
        assert {k:str(v) for k,v in new.items()}==old
    assert before==digest(OUT/'extra_trials.csv.gz')
    write(ROOT/'extra_labels.csv',labels)
    write(OUT/'extra_glitch_trials.csv.gz',overlap)
    (OUT/'overlap_check.json').write_text(json.dumps(dict(unchanged_rows=len(regular),original_hash=before,
        added_rows=len(overlap),label_count=len(labels),labels_hash=digest(ROOT/'extra_labels.csv')),indent=2)+'\n')


if __name__=='__main__':main()
