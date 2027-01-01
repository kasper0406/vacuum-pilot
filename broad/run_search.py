"""Frozen search on preselected O3b strain with streaming per-file computation."""
import json
import sys
import time
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import h5py
from scipy import signal
from inputs import HERE,DATA,RESULT,START,END,SITES,FLAGS,filename,clean_mask,digest,official
from forward import s,d,r,banks,trials,save,read
from fit import estimates

SAMPLE = json.loads((HERE/'sample.json').read_text())
N = 32
SEED = 390202712
WORK = DATA/'scored'
FILES = ('live','passing','placements','injections')


@lru_cache(maxsize=1)
def common():
    return clean_mask(),official()


def masks(g):
    joint,md5 = common()
    idx = np.arange(g,g+4096)-START
    valid = np.zeros(4096,bool)
    inside = (idx>=0)&(idx<END-START)
    valid[inside] = joint[idx[inside]]
    published = int(valid.sum())
    strain = []
    for site in SITES:
        name = filename(g,site)
        if digest(DATA/name,'md5')!=md5[name]:
            raise ValueError(f'Bad file {name}')
        with h5py.File(DATA/name) as f:
            a = f['strain/Strain']
            assert a.attrs['Xstart']==g and a.attrs['Xspacing']==1/4096
            dq = f['quality/simple/DQmask'][:]
            inj = f['quality/injections/Injmask'][:]
            assert [v.decode() for v in f['quality/simple/DQShortnames'][:][[0,1,2,4,5]]]==list(FLAGS[:5])
            assert [v.decode() for v in f['quality/injections/InjShortnames'][:][[0,1,2,4]]]==list(FLAGS[5:])
            x = a[:]*1.e21
        valid &= (dq&55==55)&(inj&23==23)&np.isfinite(x.reshape(4096,4096)).all(1)
        strain.append(signal.resample_poly(np.nan_to_num(x),1,4,window=('kaiser',8.)))
    strain = np.stack(strain)
    psds = estimates(strain,valid)
    blocks = {}
    for i in range(0,4096,64):
        ids = r.reference(psds,i)
        if ids and valid[i:i+64].all():
            blocks[i] = [psds[j] for j in ids]
    return strain,blocks,dict(file=g,mask_seconds=published,valid=int(valid.sum()),
                live=60*len(blocks),blocks=' '.join(map(str,blocks)))


def part(tag,g):
    return WORK/f'{tag}-{g}.csv.gz'


def process(g):
    start = time.monotonic()
    b = banks()[1]
    x,blocks,info = masks(g)
    assert blocks
    if not part('passing',g).exists():
        rows = []
        for i,ws in blocks.items():
            rows.extend(s.triggers(s.windows(x,i),r.pool(ws),b,g,i))
        save(part('live',g),[info])
        save(part('passing',g),rows)
    if not part('injections',g).exists():
        pars,rows = trials(g,x,blocks,N,SEED,b)
        save(part('placements',g),pars)
        save(part('injections',g),rows)
    print(g,info['live'],'live s',round(time.monotonic()-start,1),'wall s',flush=True)


def collect():
    for tag in FILES:
        rows = [row for g in SAMPLE for row in read(part(tag,g))]
        save(RESULT/(tag+'.csv'+('.gz' if tag in ('passing','injections') else '')),rows)


def run():
    WORK.mkdir(exist_ok=True,parents=True)
    for name,value in json.loads((HERE/'metadata.json').read_text()).items():
        if digest(DATA/name)!=value:
            raise ValueError(name)
    pending = [g for g in SAMPLE if not part('injections',g).exists()]
    active = {}
    with ProcessPoolExecutor(2) as pool:
        while pending or active:
            for g in list(active):
                if active[g].done():
                    active.pop(g).result()
            for g in list(pending):
                if len(active)==2:
                    break
                if all((DATA/filename(g,d)).exists() for d in SITES):
                    active[g] = pool.submit(process,g)
                    pending.remove(g)
            if pending and not active and '--wait' not in sys.argv:
                raise RuntimeError(f'Missing strain {pending}')
            if pending or active:
                time.sleep(2)
    collect()


if __name__=='__main__':
    run()
