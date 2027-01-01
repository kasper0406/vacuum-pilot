"""Reproduce the two-site search summary, sensitivity and conditional bounds offline."""
from collections import Counter,defaultdict
import numpy as np
from run_search import SAMPLE,N,SEED
from inputs import RESULT
from forward import s,KINDS,STRENGTH,CUT,read,save,bound
from analysis import timing,ordered,shape
from direction import AMP


def exposures():
    return {int(a['file']):int(a['live']) for a in read(RESULT/'live.csv')}


def decoded(k):
    if k<138:
        return shape(k)
    _,p,a,beta = shape(k-72)
    return 'quadrupole',p,a,beta


def background(live):
    hours = sum(live.values())/3600
    data = read(RESULT/'passing.csv.gz')
    shifts = {int(k):[] for k in s.SHIFTS}
    for t in data:
        shifts[int(t['shift'])].append(t)
    tab = []
    for k,group in shifts.items():
        peak = ordered(group)[0]
        tab.append(dict(shift=k,seconds=sum(live.values()),n=len(group),per_hour=len(group)/hours,
            high=sum(float(a['score'])>CUT for a in group),maximum=float(peak['score']),
            H=timing(peak)[0],L=timing(peak)[1]))
    save(RESULT/'shifts.csv',tab)
    zero = ordered(shifts[0])
    bg = ordered([a for t in list(shifts.values())[1:] for a in t])
    save(RESULT/'real.csv',zero)
    candidates = []
    for group,sequence in [('real',zero),('shift',bg)]:
        for i,z in enumerate(sequence[:5],1):
            t,u = timing(z)
            score = float(z['score'])
            name,p,a,beta = decoded(int(float(z['shape'])))
            k = sum(j['maximum']>=score for j in tab[1:])
            tail = [a for a in bg if float(a['score'])>=score]
            candidates.append(dict(group=group,rank=i,file=z['file'],block=z['block'],H=t,L=u,
                lag_ms=float(z['delay'])*1000/s.d.RATE,shape=name,p=p,a=a,beta=beta,
                score=score,raw_R=z['R'],shifts_ge=k,rank_fraction=(1+k)/len(tab) if group=='real' else '',
                seconds_ge=len(tail),distinct_H=len(set(a['second'] for a in tail)),
                distinct_L=len(set(a['other'] for a in tail))))
    save(RESULT/'loudest.csv',candidates)
    file_stats = []
    for g,t in live.items():
        stats = dict(file=g,live=t)
        for tag,group in [('real',zero),('shift',bg)]:
            v = [float(a['score']) for a in group if int(a['file'])==g]
            stats[tag+'_n'] = len(v)
            stats[tag+'_high'] = sum(a>CUT for a in v)
            stats[tag+'_maximum'] = max(v,default='')
        file_stats.append(stats)
    save(RESULT/'files.csv',file_stats)
    print('live hours',hours,'real',len(zero),'shift',len(bg),'real per hour',len(zero)/hours,
          'shift per hour',len(bg)/45/hours,'maxima',np.percentile([a['maximum'] for a in tab[1:]],[0,50,100]))
    print('counts >25',tab[0]['high'],sum(a['high'] for a in tab[1:]))
    print(candidates[0])
    return tab[0]['high']


def efficiency(live,n):
    total = sum(live.values())
    weights = {g:t/total/N for g,t in live.items()}
    margin = np.sqrt(.5*np.log(20)*N*sum(x*x for x in weights.values()))
    mu = bound(n)
    groups = defaultdict(list)
    for a in read(RESULT/'injections.csv.gz'):
        groups[a['kind'],float(a['hrss22'])].append(a)
    out = []
    for kind in KINDS:
        for amp in STRENGTH:
            group = groups[kind,amp]
            assert Counter(int(t['file']) for t in group)=={g:N for g in live}
            w = np.array([weights[int(t['file'])] for t in group])
            hits = np.array([int(t['timed']) for t in group])
            any_peak = np.array([int(t['recovered']) for t in group])
            efficiency = float(hits@w)
            low = max(efficiency-margin,0.)
            forward = not kind.startswith('reverse')
            upper = (mu/(total/86400*low) if low>0 else np.inf) if forward else ''
            out.append(dict(kind=kind,hrss22=amp,trials=len(hits),timed=hits.sum(),
                  timed_eff=efficiency,recovered=any_peak.sum(),support_eff=float(any_peak@w),
                  lower95=low if forward else '',high=n,mu95=mu,days=total/86400,limit90_day=upper))
            print(kind,amp,round(efficiency,3),round(any_peak@w,3),round(upper,3) if forward else '-')
    save(RESULT/'limits.csv',out)


def reversal(live):
    data = read(RESULT/'direction.csv.gz')
    rows = []
    for k in KINDS:
        group = [a for a in data if a['kind']==k]
        assert len(group)==len(SAMPLE)*N
        w = np.array([live[int(t['file'])]/sum(live.values())/N for t in group])
        yes = np.array([bool(int(t['overlap'])) for t in group])
        ratio = np.array([float(t['forward'])/float(t['reverse']) for t in group])
        good = ratio>1
        rows.append(dict(kind=k,hrss22=AMP,total=len(group),passed=yes.sum(),
                         prefer_forward=good.sum(),both=(good&yes).sum(),
                         weighted_pass=float(w@yes),weighted_prefer=float(w@good),
                         weighted_both=float(w@(yes&good)),median_ratio=float(np.median(ratio))))
        print(k,'support and direction',round(w@yes,3),round(w@(yes&good),3))
    save(RESULT/'reversal.csv',rows)


if __name__=='__main__':
    live = exposures()
    n = background(live)
    efficiency(live,n)
    reversal(live)
