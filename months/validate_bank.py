"""Reproduce the fixed independent validation from archived per-trial tables."""
from collections import defaultdict
import json
import sys
import numpy as np
from sample import RESULT,BROAD,manifest
from stream import read_pair
from forward import s,read,save
from engine import SAMPLES

BANKS = (174,302)
N = SAMPLES['validation']
MODES = ('calibrated','matched')


def collect():
    exposure,files,noise,pars,trials = [],{},[],[],[]
    for g,_ in manifest()['validation']:
        rec = read_pair(g)
        assert rec['stage']=='validation'
        exposure.append(rec['live'])
        files.update(rec['hashes'])
        noise.extend(dict(file=g,**a) for a in rec['passing'])
        pars.extend(rec['placements'])
        trials.extend(rec['trials'])
    (RESULT/'validation_hashes.json').write_text(json.dumps(files,indent=2)+'\n')
    for key,rows in [('live.csv',exposure),('noise.csv.gz',noise),('placements.csv',pars),('trials.csv.gz',trials)]:
        save(RESULT/('validation_'+key),rows)


def thresholds(bg,hours):
    fixed = {int(t['shapes']):float(t['cut']) for t in read(BROAD/'results/long_rates.csv')}
    scores = {n:sorted((float(a['score']) for a in bg if int(a['shapes'])==n),reverse=True) for n in BANKS}
    count = round(hours)
    assert 0<count<min(map(len,scores.values()))
    while count and any(v[count-1]==v[count] for v in scores.values()):
        count -= 1
    assert count>0
    matched = {n:(v[count-1]+v[count])/2 for n,v in scores.items()}
    assert min(matched.values())>s.FLOOR
    return dict(calibrated=fixed,matched=matched)


def accepted(row,n,cut):
    key = str(n)
    if float(row['score'+key])<=cut:
        return False
    if row['kind'].startswith('binary_'):
        return True
    return float(row['pre'+key])<=cut and abs(float(row['offset'+key]))<=.05


def compare():
    files = read(RESULT/'validation_live.csv')
    bg = read(RESULT/'validation_noise.csv.gz')
    trials = read(RESULT/'validation_trials.csv.gz')
    gps = [int(a['file']) for a in files]
    assert gps==[g for g,_ in manifest()['validation']]
    hours = sum(int(a['live']) for a in files)*45/3600
    cuts = thresholds(bg,hours)
    groups = defaultdict(list)
    for a in trials:
        groups[a['kind'],float(a['level'])].append(a)
    assert len(groups)==24
    rng = np.random.default_rng(390202723)
    ix = rng.integers(0,6,size=(20000,6,6))+np.arange(6)[None,:,None]*6
    ix = ix.reshape(-1,len(gps))
    paired,rates,checks = [],[],{}
    for mode,c in cuts.items():
        counts = {}
        for n in BANKS:
            counts[n] = sum(float(a['score'])>c[n] for a in bg if int(a['shapes'])==n)
            rates.append(dict(mode=mode,shapes=n,threshold=c[n],hours=hours,n=counts[n],per_hour=counts[n]/hours))
        print(mode,counts,'shift hours',hours)
        if mode=='calibrated':
            checks['noise'] = counts[302]<2*counts[174]
        else:
            assert counts[302]==counts[174]
        binary_n,binary_pass = 0,0
        for (kind,level),rows in sorted(groups.items()):
            assert len(rows)==len(gps)*N
            wins = {n:np.array([accepted(a,n,c[n]) for a in rows],int) for n in BANKS}
            diff = wins[302]-wins[174]
            # Each file contributes exactly N trials. No exposure weighting for this paired benchmark.
            assert [int(t['file']) for t in rows]==np.repeat(gps,N).tolist()
            file_means = diff.reshape(len(gps),N).mean(1)
            lo,hi = np.percentile(file_means[ix].mean(1),[2.5,97.5])
            q = dict(mode=mode,kind=kind,level=level,n=len(rows),
                     bank174=wins[174].sum(),bank302=wins[302].sum(),gained=sum(diff>0),
                     lost=sum(diff<0),change=diff.mean(),low=lo,high=hi)
            paired.append(q)
            if kind.startswith('binary_'):
                binary_n += len(rows)
                binary_pass += int(wins[302].sum())
            elif kind=='long_clock':
                checks[f'{mode}_gain_{level}'] = bool(diff.mean()>=.25 and lo>0)
                if level==2:
                    checks[mode+'_efficiency'] = bool(wins[302].mean()>=.70)
                print(kind,level,q['bank174'],q['bank302'],round(lo,3),round(hi,3))
            elif level==2 and kind!='pulsed':
                checks[mode+'_'+kind] = bool(diff.mean()>=-.05)
        checks[mode+'_binary'] = binary_pass/binary_n<.05
        print('binary',binary_pass,binary_n)
    save(RESULT/'validation_rates.csv',rates)
    save(RESULT/'validation_pairs.csv',paired)
    verdict = {'pass':all(checks.values()),'criteria':checks}
    (RESULT/'decision.json').write_text(json.dumps(verdict,indent=2)+'\n')
    print(verdict)


if __name__=='__main__':
    if '--collect' in sys.argv:
        collect()
    compare()
