"""Secondary analyses of the frozen O3a trials. Never writes the primary cutoffs."""
import csv
import json
import numpy as np
from metrics import SEARCH, LOCK, OUT, LEVELS, interval, read, threshold, save


def extra():
    cuts = json.loads(LOCK.read_text())
    diffs, rates, trial, files, real = [], [], [], [], []
    for group in ("cal","test"):
        data, noise, events = (read(group, c) for c in ("injections","noise","events"))
        if group == "cal":
            contrast_cut = threshold(data['full_contrast'][data['kind']=='binary'],.05)
            # Charge vetoed slides to the exposure. Exactly one gate on the
            # contrast, followed by one order statistic on full log power.
            z = noise["shift"]!=0
            powers = np.where(noise["full_contrast"][z]>contrast_cut,noise["full_log"][z],-1.)
            power_cut = threshold(powers,cuts['per_hour']/3600.)
            assert power_cut>0
        def gate(d):
            return (d["full_log"]>power_cut)&(d["full_contrast"]>contrast_cut)
        def select(method, d):
            if method == 'joint':
                return gate(d)
            return d[method]>cuts['time'][method]
        achieved = {}
        for method in (*SEARCH,'joint'):
            accepted = select(method,noise)
            for file in np.unique(noise["file"]):
                for label,flag in [('zero',noise["shift"]==0),('slides',noise["shift"]!=0)]:
                    i = (noise["file"]==file)&flag
                    files.append(dict(group=group,file=int(file),source=label,method=method,
                                **interval(accepted[i],noise['block'][i]//128,3600)))
            z = noise["shift"]!=0
            achieved[method] = 3600*accepted[z].mean()
        with (OUT/f"{group}_glitches.csv").open() as f:
            gl = {int(float(r['event_time'])) for r in csv.DictReader(f) if int(r["retained"])}
        for label,flag,scale in [('zero',~z,3600),('slides',z,3600),
                                 ('glitch',(~z)&np.isin(noise["gps"],list(gl)),1)]:
            rates.append(dict(group=group,source=label,contrast_cut=contrast_cut,power_cut=power_cut,
                         **interval(gate(noise)[flag],noise['block'][flag]//128,scale)))
        for event,passed in zip(events['event'],gate(events)):
            real.append(dict(group=group,event=event,joint_pass=int(passed)))
        for s in LEVELS:
            log = (data['snr']==s)&(data['kind']=='log')
            bbh = (data['snr']==s)&(data['kind']=='binary')
            np.testing.assert_array_equal(data['gps'][log], data['gps'][bbh])
            for method in (*SEARCH,'joint'):
                hit = select(method,data).astype(int)
                diffs.append(dict(group=group,method=method,snr=s,slides_per_hour=achieved[method],
                     **interval(hit[log]-hit[bbh],data['block'][log]//128,100)))
            for label,flag in [('log',log),('binary',bbh)]:
                trial.append(dict(group=group,kind=label,snr=s,slides_per_hour=achieved['joint'],
                       **interval(gate(data)[flag],data['block'][flag]//128)))
    for name,rows in [('family_gap_pp',diffs),('file_rates',files),('joint_rates',rates),
                      ('joint_trials',trial),('joint_mergers',real)]:
        save(name+'.csv',rows)


if __name__ == "__main__":
    extra()
