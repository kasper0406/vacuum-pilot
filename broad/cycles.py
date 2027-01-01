"""Exploratory noiseless bank coverage test. No O3b strain or candidate rankings."""
import numpy as np
from inputs import RESULT
from forward import models,save,banks,r
from phase_probe import coefficient,STARTS
from overlaps import unit,weights,overlap


def run():
    b = banks()[1]
    w = weights()
    templates = unit(np.concatenate([b[0],b[2]]),w)
    # Same waveform prescription and p grid as the power-law templates.
    extra = unit(np.stack([r.power_law(p,a) for p in (1.,1.3,1.6,1.9)
                          for a in np.arange(10.25,18.01,.25)]),w)
    table = []
    for start in STARTS:
        for j in range(3,7):
            a,c = coefficient(j,start,10.)
            h,_ = models(j,start,a,0.,0.,35.,350.,.24,0.,3.,0.)
            test = unit(h[0,0],w)
            standard = float(overlap(test,templates).max())
            more = float(overlap(test,extra).max())
            table.append(dict(profile=j,start=start,a=a,cycles=c,bank=standard,more_cycles=max(standard,more)))
    save(RESULT/'coverage.csv',table)
    for start in STARTS:
        print(start,[(round(a['bank'],3),round(a['more_cycles'],3)) for a in table if a['start']==start])


if __name__=='__main__':
    run()
