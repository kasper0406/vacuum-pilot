"""Descriptive attribution for the strongest injections, without changing any decisions."""
from collections import Counter,defaultdict
from concurrent.futures import ProcessPoolExecutor
import time
import sys
import numpy as np
from run_search import SAMPLE,N,part,masks
from inputs import RESULT
from forward import s,r,d,banks,save,read,KINDS,CUT
from direction import replay,AMP

STRENGTH = 5.


def reason(z,score,record):
    # First applicable check in this ordering. Conditions may overlap.
    if float(record['pre'])>CUT:
        return 'preexisting'
    if z['A']<r.MIN:
        return 'minimum_power'
    if z['A']-z['old']<=r.prior.CONTRAST:
        return 'binary_contrast'
    if z['sup_wide']-z['lognet']>r.GUARD or z['near']>z['lognet']:
        return 'binary_sum'
    if score<=CUT:
        return 'penalty' if z['R']>CUT else 'score'
    if abs(float(record['offset']))>.05:
        return 'timing'
    return 'accepted'


def job(g):
    x,blocks,_ = masks(g)
    groups = defaultdict(list)
    for a in read(part('placements',g)):
        groups[(int(a['second'])-g)//64*64].append(a)
    results = []
    b = banks()[1]
    recorded = {(int(a['trial']),a['kind']):a for a in read(part('injections',g)) if float(a['hrss22'])==STRENGTH}
    for i,group in groups.items():
        w = r.pool(blocks[i])
        buf = s.windows(x,i)
        for a in group:
            ix = np.array([int(a['second'])-g-i-2])
            tile = s.recenter(buf,ix,ix)
            strain = replay(a)[:3]/AMP*STRENGTH
            z,score = s.score(tile+strain,w,b)
            for k,kind in enumerate(KINDS[:3]):
                rec = recorded[int(a['trial']),kind]
                assert np.isclose(float(rec['score']),score[k],atol=.003)
                v = dict(zip(r.FIELDS,z[k]))
                why = reason(v,score[k],rec)
                assert (why=='accepted')==bool(int(rec['timed']))
                results.append(dict(file=g,trial=a['trial'],kind=kind,reason=why,score=score[k],
                                    snr=rec['snr'],R=v['R'],A=v['A'],binary=v['binary']))
    save(part('losses',g),results)
    print(g,len(results),flush=True)


def collect():
    pending = [g for g in SAMPLE if not part('losses',g).exists()]
    active = {}
    with ProcessPoolExecutor(2) as pool:
        while pending or active:
            for g in list(active):
                if active[g].done():
                    active.pop(g).result()
            for g in list(pending):
                if len(active)==2:
                    break
                if part('injections',g).exists():
                    active[g] = pool.submit(job,g)
                    pending.remove(g)
            if pending and not active and '--wait' not in sys.argv:
                raise RuntimeError('Run the primary search first')
            if pending or active:
                time.sleep(2)
    save(RESULT/'strong.csv.gz',[a for g in SAMPLE for a in read(part('losses',g))])


def summarize():
    rows = read(RESULT/'strong.csv.gz')
    table = []
    for kind in KINDS[:3]:
        counts = Counter(a['reason'] for a in rows if a['kind']==kind)
        assert sum(counts.values())==len(SAMPLE)*N
        table.append(dict(kind=kind,**{k:counts[k] for k in ('accepted','preexisting','minimum_power',
                           'binary_contrast','binary_sum','penalty','score','timing')}))
        print(table[-1])
    save(RESULT/'losses.csv',table)


if __name__=='__main__':
    if '--run' in sys.argv:
        collect()
    summarize()
