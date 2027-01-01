"""Descriptive sensitivity of the fixed >19 result to files and adjacent seconds."""
from collections import defaultdict
import numpy as np
from inputs import RESULT
from forward import s,read,save


def summarize(name,live,passes,rng):
    files = read(RESULT/live)
    shifts = {k:j for j,k in enumerate(s.SHIFTS)}
    rows = read(RESULT/passes)
    hits = defaultdict(set)
    for a in rows:
        if float(a['score'])>19:
            hits[int(a['file']),int(a['shift'])].add(int(a['second']))
    hours = np.array([int(a['live'])/3600. for a in files])
    counts = np.zeros((len(files),len(shifts)),int)
    clusters = np.zeros_like(counts)
    table = []
    for i,a in enumerate(files):
        for k,j in shifts.items():
            times = hits[int(a['file']),k]
            counts[i,j] = len(times)
            clusters[i,j] = sum(t-1 not in times for t in times)
        table.append(dict(sample=name,file=a['file'],hours=hours[i],real=counts[i,0],
                         shift_mean=counts[i,1:].mean(),clusters=clusters[i,0],
                         shift_clusters=clusters[i,1:].mean()))
    # Stratify the bootstrap as in the draw. Each file keeps all 46 alignments.
    idx = rng.integers(0,8,size=(20000,6,8))+np.arange(6)[None,:,None]*8
    idx = idx.reshape(-1,len(files))
    delta = counts[:,0]-counts[:,1:].mean(1)
    rates = delta[idx].sum(1)/hours[idx].sum(1)
    low,high = np.percentile(rates,[2.5,97.5])
    loo = (delta.sum()-delta)/(hours.sum()-hours)
    observed = counts.sum(0)
    rank = (1+sum(observed[1:]>=observed[0]))/len(shifts)
    summary = dict(sample=name,hours=hours.sum(),real=observed[0],mean=observed[1:].mean(),
                   fraction=rank,gap=delta.sum()/hours.sum(),low=low,high=high,
                   leave_one_min=loo.min(),leave_one_max=loo.max(),
                   files_with_hits=sum(counts[:,0]>0),clusters=clusters[:,0].sum(),
                   mean_clusters=clusters[:,1:].sum(0).mean())
    print(summary)
    return table,summary,rates


def main():
    rng = np.random.default_rng(390202716)
    a,u,x = summarize('primary','live.csv','passing.csv.gz',rng)
    b,v,y = summarize('replication','repl_live.csv','repl_pass.csv.gz',rng)
    save(RESULT/'count_files.csv',a+b)
    save(RESULT/'count_summary.csv',[u,v])
    low,high = np.percentile(y-x,[2.5,97.5])
    change = dict(replication_minus_primary=v['gap']-u['gap'],low=low,high=high)
    save(RESULT/'count_difference.csv',[change])
    print(change)


if __name__=='__main__':
    main()
