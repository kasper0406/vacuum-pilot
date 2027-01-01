"""Noiseless diagnostic for the extended bank on numerical clocks with varied edges."""
import numpy as np
from survey import r,OUT,save,read
from clock_check import clock_signals
from challenge import banks
from overlaps import unit,weights,overlap


def run():
    base,extra = banks()
    w = weights()
    templates = unit(np.concatenate([extra[0],extra[2]]),w)
    n = len(base[0])+len(base[2])
    profiles = r.profiles()
    rows = []
    for i,params in enumerate(read(OUT/'clock_comparison.csv')):
        curve = profiles[int(params['profile'])]
        args = [float(params[k]) for k in ('start','a','phase')]
        for taper in (.24,.36):
            h,_ = clock_signals(curve,*args,taper=taper)
            m = overlap(unit(h[1],w),templates)
            old = max(m[:n])
            if taper==.24:
                np.testing.assert_allclose(old,float(params['derivative_bank']),atol=.00001)
            rows.append(dict(example=i,taper=taper,base=old,extended=m.max()))
    save(OUT/'transfer_test.csv',rows)
    for taper in (.24,.36):
        for method in ('base','extended'):
            v = np.array([a[method] for a in rows if a['taper']==taper])
            print(taper,method,np.percentile(v,[0,5,50,95,100]),sum(v>=.97))


if __name__ == '__main__':
    run()
