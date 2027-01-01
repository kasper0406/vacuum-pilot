"""Fresh-data driver. Skip expensive fits for background only when power < 12.5.
Any resampled decision threshold must remain above the shortcut. A per-file cache
allows processing already-downloaded pairs while waiting for the others.
"""
import json
import time
import hashlib
import gzip
import fcntl
import sys
from pathlib import Path
from fresh import FRESH,HERE,DATA,IFOS,SIZES
import scoring as s

SCREEN=12.5


def main(subset=None):
    lock=json.loads(s.LOCK.read_text())
    assert s.hashes()==lock["hashes"]
    assert min(lock['floors'].values())>SCREEN
    s.MIN_LOG=SCREEN
    rows={key:[] for key in ('noise','injections','events')}
    banks=s.templates()
    used={}
    cache=DATA.parent/'expanded'
    cache.mkdir(exist_ok=True)
    for gps in (FRESH if subset is None else subset):
        start=time.time()
        files={}
        for d,length in zip(IFOS,SIZES[gps]):
            path=DATA/f"{d[0]}-{d}_GWOSC_O3a_4KHZ_R1-{gps}-4096.hdf5"
            if path.stat().st_size!=length:
                raise ValueError(f"{path} size error")
            files[path.name]=s.digest(path)
        used.update(files)
        key=hashlib.sha256(json.dumps([files,lock,s.digest(Path(__file__))],sort_keys=True).encode()).hexdigest()
        target=cache/(key+'.json.gz')
        with (cache/(key+'.lock')).open('a') as f:
            fcntl.flock(f,fcntl.LOCK_EX)
            if not target.exists():
                out=s.process(gps,banks)
                temp=target.with_suffix('.partial')
                with gzip.open(temp,'wt',compresslevel=2) as g:
                    json.dump(out,g,default=lambda v:v.item(),allow_nan=False)
                temp.replace(target)
            with gzip.open(target,'rt') as g:
                out=json.load(g)
        for k,r in out.items():
            rows[k].extend(r)
        print(gps,{k:len(v) for k,v in out.items()},round(time.time()-start,1),flush=True)
    if subset is None:
        assert used==json.loads((HERE/'inputs.json').read_text())
        for k,r in rows.items():
            s.write('test_'+k+'.csv'+('' if k=='events' else '.gz'),r)


if __name__=="__main__":
    main(FRESH[:3] if sys.argv[1:]==['early'] else FRESH[3:] if sys.argv[1:]==['late'] else None)
