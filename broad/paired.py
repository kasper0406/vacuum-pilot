"""Retrospective equal-count comparison on shifted evaluation data, with paired losses."""
import numpy as np
from inputs import RESULT
from forward import s,read,save
from long_sweeps import PROBE,SHIFTS,STARTS,HEIGHTS


def compare():
    live = {int(t['file']):int(t['live']) for t in read(RESULT/'live.csv')}
    hours = sum(live[g] for g in PROBE)*len(SHIFTS)/3600
    target = round(hours)
    rates = read(RESULT/'long_rates.csv')
    cuts,results = [],[]
    choices = {}
    for entry,bg,inj in zip(rates,('passing','long_bg'),('phase_trials','long_inj')):
        n = int(entry['shapes'])
        scores = sorted((float(a['score']) for a in read(RESULT/(bg+'.csv.gz'))
                         if int(a['file']) in PROBE and int(a['shift'])!=0),reverse=True)
        cut = (scores[target-1]+scores[target])/2.
        assert cut>s.FLOOR and sum(q>cut for q in scores)==target
        cuts.append(dict(shapes=n,cut=cut,hours=hours,n=target,rate=target/hours))
        for mode,threshold in [('calibrated',float(entry['cut'])),('matched',cut)]:
            decisions = {}
            for a in read(RESULT/(inj+'.csv.gz')):
                if float(a['omega'])!=10.:
                    continue
                key = (int(a['file']),int(a['trial']),a['kind'],float(a['start']),float(a['hrss22']))
                decisions[key] = int(float(a['pre'])<=threshold<float(a['score']) and abs(float(a['offset']))<=.05)
            choices[n,mode] = decisions
    rng = np.random.default_rng(390202717)
    # Retain both file positions per time stratum in every resample.
    ix = rng.integers(0,2,size=(20000,6,2))+np.arange(6)[None,:,None]*2
    ix = ix.reshape(-1,len(PROBE))
    for mode in ('calibrated','matched'):
        a,b = choices[174,mode],choices[302,mode]
        assert a.keys()==b.keys()
        for kind in ('clock','quadrupole'):
            for start in STARTS:
                for level in HEIGHTS:
                    keys = sorted(k for k in a if k[2:]==(kind,start,level))
                    diff = np.array([b[k]-a[k] for k in keys])
                    file_means = np.array([np.mean([b[k]-a[k] for k in keys if k[0]==g]) for g in PROBE])
                    low,high = np.percentile(file_means[ix].mean(1),[2.5,97.5])
                    row = dict(mode=mode,kind=kind,start=start,hrss22=level,n=len(keys),
                               bank174=sum(a[k] for k in keys),bank302=sum(b[k] for k in keys),
                               gained=sum(diff==1),lost=sum(diff==-1),change=diff.mean(),low=low,high=high)
                    results.append(row)
                    if level==2.:
                        print(mode,kind,start,row['bank174'],row['bank302'],round(low,3),round(high,3))
    save(RESULT/'paired_cuts.csv',cuts)
    save(RESULT/'paired.csv',results)


if __name__=='__main__':
    compare()
