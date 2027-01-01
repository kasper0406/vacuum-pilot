"""Resumable processing. Consume the downloads in a small bounded scratch area."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import gzip
import json
import time
import numpy as np
from sample import CACHE,RAW,RESULT,SITES,inputs,manifest,filename,BROAD

DONE = CACHE/'done'
RECORD = CACHE/'records'


def record(g):
    return RECORD/f'{g}.json.gz'


def completed(g):
    return DONE/f'{g}.json'


def native(value):
    if isinstance(value,np.generic):
        return value.item()
    raise TypeError(type(value))


def read_pair(g):
    path = record(g)
    meta = json.loads(completed(g).read_text())
    if inputs.digest(path)!=meta['digest']:
        raise ValueError(f'Damaged result for {g}')
    with gzip.open(path,'rt') as f:
        return json.load(f)


def verify(result,stage,g):
    from engine import SAMPLES,ORIGINAL
    info = result['live']
    blocks = set(map(int,info['blocks'].split()))
    assert info['file']==g and stage==result['stage']
    assert len(blocks)*60==info['live'] and blocks.issubset(range(0,4096,64))
    assert len(result['placements'])==SAMPLES[stage]
    assert len(result['trials'])==SAMPLES[stage]*(24 if stage=='validation' else 18)
    seen = set()
    for a in result['passing']:
        key = (a.get('shapes',302),a['second'],a['shift'])
        assert key not in seen and key[2] in ORIGINAL
        seen.add(key)
        i = (a['second']-g)//64*64
        assert i in blocks and 2<=a['second']-g-i<62
        if stage=='validation':
            assert key[2]!=0
        else:
            assert a['other']==g+i+2+(a['second']-g-i-2+key[2])%60
            assert (a['score']>25)==('forward' in a)


def process(g,stage):
    from engine import evaluate
    start = time.monotonic()
    result = evaluate(g,stage)
    verify(result,stage,g)
    tmp = record(g).with_suffix('.part')
    tmp.write_bytes(gzip.compress(json.dumps(result,default=native,allow_nan=False,
                                            separators=(',',':')).encode(),compresslevel=3,mtime=0))
    with gzip.open(tmp,'rt') as f:
        verify(json.load(f),stage,g)
    tmp.replace(record(g))
    meta = dict(digest=inputs.digest(record(g)),live=result['live']['live'],stage=stage)
    path = completed(g)
    finish = path.with_suffix('.tmp')
    finish.write_text(json.dumps(meta))
    finish.replace(path)
    return meta['live'],round(time.monotonic()-start,1)


def release(g):
    # Only these two temporary files from months/acquire.py, after verifying the checkpoint.
    pair = read_pair(g)
    for site in SITES:
        name = filename(g,site)
        path = RAW/name
        if path.is_file() and not path.is_symlink() and inputs.digest(path)==pair['hashes'][name]:
            path.unlink()


def run(stage,workers,wait,cleanup):
    for path in (DONE,RECORD,RESULT):
        path.mkdir(exist_ok=True,parents=True)
    for k,h in json.loads((BROAD/'metadata.json').read_text()).items():
        if inputs.digest(inputs.DATA/k)!=h:
            raise ValueError(k)
    if stage=='survey':
        decision = json.loads((RESULT/'decision.json').read_text())
        if not decision['pass']:
            raise ValueError('Validation criteria not met')
    if stage=='survey':
        from inspect_hits import retain
        high = {}
    pairs = [g for g,_ in manifest()[stage]]
    remaining = [g for g in pairs if not completed(g).is_file()]
    if cleanup or stage=='survey':
        for g in pairs:
            if g in remaining or not all((RAW/filename(g,k)).exists() for k in SITES):
                continue
            if stage=='survey':
                retain(g,high,read_pair(g)['passing'])
            if cleanup:
                release(g)
    active = {}
    count = len(pairs)-len(remaining)
    live = sum(json.loads(completed(g).read_text())['live'] for g in pairs if g not in remaining)
    with ProcessPoolExecutor(workers) as pool:
        while remaining or active:
            for g in list(active):
                if active[g].done():
                    seconds,wall = active.pop(g).result()
                    if stage=='survey':
                        retain(g,high,read_pair(g)['passing'])
                    if cleanup:
                        release(g)
                    count += 1
                    live += seconds
                    print(stage,count,'of',len(pairs),g,seconds,'s',round(live/3600,3),'h',wall,'wall s',flush=True)
            files = {f.name for f in RAW.glob('*.hdf5')}
            for g in list(remaining):
                if len(active)>=workers:
                    break
                if all(filename(g,k) in files for k in SITES):
                    active[g] = pool.submit(process,g,stage)
                    remaining.remove(g)
            if remaining and not active and not wait:
                raise RuntimeError(f'Missing {len(remaining)} pairs')
            if active or remaining:
                time.sleep(2)


if __name__=='__main__':
    args = argparse.ArgumentParser()
    args.add_argument('stage',choices=['validation','survey'])
    args.add_argument('--workers',type=int,default=3)
    args.add_argument('--wait',action='store_true')
    args.add_argument('--release',action='store_true')
    opt = args.parse_args()
    run(opt.stage,opt.workers,opt.wait,opt.release)
