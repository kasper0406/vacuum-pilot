"""One fixed soft-veto search, 45 equal-exposure time shifts and paired injections."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import csv
import gzip
import json
import sys
import time
import numpy as np
from select_data import HERE, MANIFEST, HASHES, CACHE, EXCLUDED

sys.path.insert(0,str(HERE.parent/'power'))
import ranking as r
import soft
from ranking import d

OUT = HERE/'results'
WORK = HERE.parent/'.inputs'/'survey'
SAMPLE = json.loads(MANIFEST.read_text())
DATES = list(map(int,SAMPLE))
assert len(DATES) == 24 and EXCLUDED.isdisjoint(DATES)
SHIFTS = np.r_[0,8:53]
FLOOR = json.loads((HERE.parent/'power/results/confirmation.json').read_text())['floors']['soft']
assert FLOOR == 15.82838249206543 and r.MIN < FLOOR/r.MAXR
HIGH = 25.
ROT = np.exp(2j*np.pi*d.F*(np.arange(4)[:,None]-1))


def save(path,rows):
    """Atomic CSV writes with a reproducible gzip header."""
    import io
    buf = io.StringIO(newline='')
    writer = csv.DictWriter(buf, fieldnames=rows[0],lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    data = buf.getvalue().encode()
    if path.suffix == '.gz':
        data = gzip.compress(data,compresslevel=5,mtime=0)
    tmp = path.with_suffix('.tmp')
    tmp.write_bytes(data)
    tmp.replace(path)


def read(path):
    with (gzip.open(path,'rt') if path.suffix=='.gz' else path.open()) as f:
        return list(csv.DictReader(f))


def masks(gps):
    x,good,known,clean,psds = r.from_file(gps)
    # Include excluded events whose ±8 s crosses a file boundary.
    for t in d.events().values():
        s = int(t)-gps
        if -8 <= s < 4104 and not 0 <= s < 4096:
            raise ValueError(f'Cross-boundary catalog event near {gps}')
    blocks = {}
    for i in range(0,4096,64):
        ids = r.reference(psds,i)
        if ids and clean[i:i+64].all():
            blocks[i] = [psds[j] for j in ids]
    return x,blocks,dict(file=gps,good=int(sum(good)),clean=int(sum(clean)),
        catalog=' '.join(known),live=len(blocks)*60,blocks=' '.join(map(str,blocks)))


def windows(x,block):
    a = x[:,block*d.FS:(block+64)*d.FS]
    return d.windows(np.stack([a[:,k*d.FS:k*d.FS+d.N] for k in range(0,60,4)]))


def recenter(buf,h,l):
    # Rephase sites separately, including the original lag margins.
    return np.stack((buf[h//4,0]*ROT[h%4],buf[l//4,1]*ROT[l%4]),axis=1)


def shortlist(buf,w,b):
    # soft <= R <= 1.35 min(H,L) at the winning coincident sample.
    # Start with every H sample that can possibly win. Look up all L partners.
    hit = np.zeros((60,len(SHIFTS)),bool)
    for bank in (b[0],b[2]):
        h,l = r.pairpow(r.prior.powers(buf,w,bank,2,6))
        i,j,t = np.nonzero(h >= (FLOOR-.01)/r.MAXR)
        for start in range(0,len(i),4096):
            ii,jj,tt = (v[start:start+4096,None] for v in (i,j,t))
            sec = 4*ii+tt//d.RATE
            other = (sec+SHIFTS)%60
            a = h[ii,jj,tt]
            c = l[other//4,jj,tt%d.RATE+(other%4)*d.RATE]
            q = np.minimum(r.MAXR*np.minimum(a,c),2*a*c/(a+c))
            u,v = np.nonzero(q >= FLOOR-.01)
            hit[sec[u,0],v] = True
    h,k = np.nonzero(hit)
    return h,(h+SHIFTS[k])%60,SHIFTS[k]


def score(x,w,b):
    features = r.features(x,w,b)
    return features,soft.scores(dict(zip(r.FIELDS,features.T)))


def triggers(buf,w,b,gps,block):
    h,l,offset = shortlist(buf,w,b)
    for start in range(0,len(h),24):
        sl = slice(start,start+24)
        z,scores = score(recenter(buf,h[sl],l[sl]),w,b)
        for i in np.flatnonzero(scores>FLOOR):
            k = start+i
            yield dict(file=gps,block=block,second=gps+block+2+h[k],
                       other=gps+block+2+l[k],shift=offset[k],score=scores[i],
                       **dict(zip(r.FIELDS,z[i])))


def process(args):
    gps,mode = args
    start = time.monotonic()
    b = r.banks()
    x,blocks,info = masks(gps)
    assert blocks
    rows = []
    if mode=='injections':
        from radiation import trials
        rows = trials(gps,x,blocks,b,read(WORK/f'noise-{gps}.csv.gz'))
    else:
        for i,ws in blocks.items():
            rows.extend(triggers(windows(x,i),r.pool(ws),b,gps,i))
        save(WORK/f'live-{gps}.csv',[info])
    save(WORK/f'{mode}-{gps}.csv.gz',rows)
    print(mode,gps,info['live'],'live s',round(time.monotonic()-start,1),'CPU job seconds',flush=True)


def ready(gps):
    return all((CACHE/r.filename(gps,site)).is_file() for site in r.IFOS)


def check_aux():
    hashes = json.loads((HERE.parent/'followup/inputs.json').read_text())
    for name in ['events.json','H1_O3a.csv','L1_O3a.csv']:
        assert r.digest(CACHE/name)==hashes[name]


def collect(mode):
    rows = [row for g in DATES for row in read(WORK/f'{mode}-{g}.csv.gz')]
    save(OUT/f'{mode}.csv.gz',rows)
    if mode=='noise':
        save(OUT/'live.csv',[read(WORK/f'live-{g}.csv')[0] for g in DATES])


def run(mode,workers=2,wait=False):
    check_aux()
    OUT.mkdir(exist_ok=True)
    WORK.mkdir(exist_ok=True,parents=True)
    pending = [g for g in DATES if not (WORK/f'{mode}-{g}.csv.gz').exists()]
    active = {}
    with ProcessPoolExecutor(workers) as executor:
        while pending or active:
            for g in list(active):
                if active[g].done():
                    active.pop(g).result()
            for g in list(pending):
                if len(active)>=workers:
                    break
                if ready(g) and (mode=='noise' or (WORK/f'noise-{g}.csv.gz').exists()):
                    active[g] = executor.submit(process,(g,mode))
                    pending.remove(g)
            if pending and not active and not wait:
                raise RuntimeError(f'Missing strain or noise scores for {pending}')
            if pending or active:
                time.sleep(2)
    collect(mode)


if __name__ == '__main__':
    mode = sys.argv[1]
    assert mode in ('noise','injections')
    run(mode,wait='--wait' in sys.argv)
