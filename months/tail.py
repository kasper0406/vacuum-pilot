"""Descriptive label association at each detector's original time, with shifted controls."""
import sys
import json
from collections import Counter
import numpy as np
from sample import inputs,RESULT,BROAD
from forward import s,read,save
from inspect_hits import analyze
from peak_checks import nearby,matches
from summarize_survey import secondary,summary_shape
from tables import timing,ordered


def label():
    for k,h in json.loads((BROAD/'labels.json').read_text()).items():
        if inputs.digest(inputs.DATA/k)!=h:
            raise ValueError(k)
    cat = nearby()
    detail = [a for a in read(RESULT/'detail.csv.gz') if float(a['score'])>25]
    rows = []
    for a in ordered(detail):
        h,l = timing(a)
        key,p,cycles,_ = summary_shape(a)
        item = dict(file=a['file'],second=a['second'],shift=a['shift'],H=h,L=l,score=a['score'],
                    family=key,p=p,a=cycles,delay_ms=float(a['delay'])*1000/s.d.RATE,
                    penalized=int(float(a['score'])<float(a['R'])),selected=int(secondary(a)),
                    ratio=float(a['forward'])/float(a['reverse']))
        for site,t in [('H1',h),('L1',l)]:
            group = sorted(matches(cat,site,t),key=lambda q:abs(q['dt_ms']))
            item[site+'_n'] = len(group)
            for k in ('tag','dt_ms','snr','confidence','frequency','id'):
                item[site+'_'+k] = group[0][k] if group else ''
        item['label'] = int(bool(item['H1_n'] or item['L1_n']))
        rows.append(item)
    save(RESULT/'tail.csv',rows)
    real = [dict(group='real',rank=i+1,**a) for i,a in enumerate(q for q in rows if not int(q['shift']))]
    save(RESULT/'tail_real.csv',real)


def counts():
    data = read(RESULT/'tail.csv')
    stats = []
    for selected in (0,1):
        for require in ('all','nearby','unlisted'):
            n = Counter(int(a['shift']) for a in data if (not selected or int(a['selected'])) and
                    (require=='all' or int(a['label'])==int(require=='nearby')))
            bg = [n[k] for k in s.SHIFTS[1:]]
            out = dict(direction_required=selected,records=require,real=n[0],mean=np.mean(bg),
                     low=min(bg),high=max(bg),shifts_ge=sum(q>=n[0] for q in bg))
            stats.append(out)
            print(out)
    save(RESULT/'label_counts.csv',stats)
    # Compare like with like, including shifts with no qualifying seconds.
    group = [a for a in data if int(a['selected']) and not int(a['label'])]
    maxima = {k:max((float(a['score']) for a in group if int(a['shift'])==k),default=0.)
              for k in s.SHIFTS[1:]}
    real = [dict(H=a['H'],L=a['L'],score=a['score'],
                 shifts_ge=sum(q>=float(a['score']) for q in maxima.values()),
                 shifts=len(maxima)) for a in group if not int(a['shift'])]
    if real:
        save(RESULT/'unlisted.csv',real)


if __name__=='__main__':
    if '--run' in sys.argv:
        label()
        analyze(True)
    counts()
