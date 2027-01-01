"""One fixed count test on a disjoint O3b sample."""
from concurrent.futures import ProcessPoolExecutor
import json
import random
import sys
import time
import numpy as np
from inputs import HERE,DATA,RESULT,START,END,SITES,clean_mask,official,filename,strain,store
from run_search import SAMPLE,WORK,masks,part
from forward import s,r,banks,save,read
from tables import ordered,timing

MANIFEST = HERE/'replication.json'


def choose():
    m = clean_mask()
    files = official()
    used = set(SAMPLE)
    used.update(int(k.split('-')[-2]) for k in json.loads((HERE/'follow_strain.json').read_text()))
    valid = []
    for g in range((START//4096+1)*4096,END-4095,4096):
        window = m[g-START:g-START+4096]
        if g not in used and window.reshape(-1,64).all(1).sum()>=57 and all(filename(g,d) in files for d in SITES):
            valid.append(g)
    starts = np.linspace(START,END,7)
    seed = random.Random(390202715)
    picked = []
    for a,b in zip(starts,starts[1:]):
        picked.extend(seed.sample([g for g in valid if a<=g<b],8))
    store(MANIFEST,picked)


def process(g):
    start = time.monotonic()
    b = banks()[1]
    x,blocks,info = masks(g)
    assert blocks
    rows = []
    for i,ws in blocks.items():
        rows.extend(s.triggers(s.windows(x,i),r.pool(ws),b,g,i))
    save(part('repl_live',g),[info])
    save(part('repl_pass',g),rows)
    print(g,info['live'],'live s',round(time.monotonic()-start,1),'wall s',flush=True)


def run(sample):
    WORK.mkdir(exist_ok=True,parents=True)
    pending = [g for g in sample if not part('repl_pass',g).exists()]
    active = {}
    with ProcessPoolExecutor(4) as pool:
        while pending or active:
            for g in list(active):
                if active[g].done():
                    active.pop(g).result()
            for g in list(pending):
                if len(active)==4:
                    break
                if all((DATA/filename(g,d)).exists() for d in SITES):
                    active[g] = pool.submit(process,g)
                    pending.remove(g)
            if pending and not active and '--wait' not in sys.argv:
                raise RuntimeError(f'Missing strain {pending}')
            if pending or active:
                time.sleep(2)
    for tag in ('repl_live','repl_pass'):
        rows = [row for g in sample for row in read(part(tag,g))]
        save(RESULT/(tag+'.csv'+('.gz' if tag=='repl_pass' else '')),rows)


def report():
    data = read(RESULT/'repl_pass.csv.gz')
    seconds = sum(int(a['live']) for a in read(RESULT/'repl_live.csv'))
    rows = []
    for k in s.SHIFTS:
        group = ordered([a for a in data if int(a['shift'])==k])
        top = group[0]
        h,l = timing(top)
        count = sum(float(a['score'])>19 for a in group)
        high = sum(float(a['score'])>25 for a in group)
        rows.append(dict(shift=k,seconds=seconds,floor=len(group),gt19=count,gt25=high,
                         maximum=float(top['score']),H=h,L=l))
    save(RESULT/'repl_counts.csv',rows)
    print('hours',seconds/3600,'top',rows[0])
    for key in ('floor','gt19','gt25','maximum'):
        v = rows[0][key]
        bg = np.array([a[key] for a in rows[1:]])
        print(key,v,'shift mean',bg.mean(),'range',bg.min(),bg.max(),'rank',1+sum(bg>=v),
              'gap/hr',(v-bg.mean())*3600/seconds if key!='maximum' else '-')


if __name__=='__main__':
    if '--select' in sys.argv:
        choose()
    sample = json.loads(MANIFEST.read_text())
    if '--fetch' in sys.argv:
        strain(sample,'replication_strain')
    if '--run' in sys.argv:
        run(sample)
    if '--run' in sys.argv or len(sys.argv)==1:
        report()
