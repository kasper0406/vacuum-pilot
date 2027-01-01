"""Larger exploratory sensitivity test. Two disjoint references on every injection."""
from concurrent.futures import ProcessPoolExecutor
from study import *
from metrics_run import W,REP,limits,file_ids


def worker(gps):
    b=bank()
    cs=profiles()
    x,good,known,clean,psds=from_file(gps)
    out=[]
    for block in range(0,4096,64):
        ids=reference(psds,block)
        if ids is None:continue
        ws=[psds[i] for i in ids]
        starts=block+np.arange(0,60,4)
        live=np.array([clean[i:i+8].all() for i in starts])
        if not live.any():continue
        buf=d.windows(np.stack([x[:,i*d.FS:i*d.FS+d.N] for i in starts]))
        y,pars=make_trials(buf,ws[0],live,cs,SEED+gps+block)
        results={}
        # Compare one member from each half and the corresponding half-pool.
        for tag,w,old in [('one4',ws[4],True),('half1',pool(ws[:4]),False),('half2',pool(ws[4:]),False)]:
            z=score(y,w,b,old)
            for m in (GROUP if old else OTHER):
                results[m+'_'+tag]=decision(z,m)
        for i,p in enumerate(pars):
            out.append(dict(file=gps,gps=gps+starts[p['buffer']]+3,kind=p['kind'],
                        **{k:v[i] for k,v in results.items()}))
    print(gps,len(out),flush=True)
    return out


def summary():
    x=read(OUT/'test_trials.csv.gz')
    y=read(OUT/'halves.csv.gz')
    for key in ('file','kind','gps'):np.testing.assert_array_equal(x[key],y[key])
    fl=json.loads(LOCK.read_text())['floors']
    rows=[]
    for k in KINDS:
        s=x['kind']==k
        wt=W[:,file_ids(x)[s]]
        base=None
        for m in METHODS:
            a=(x[m] if m in GROUP else y[m+'_half1'])[s]>fl[m]
            b=y[m+('_one4' if m in GROUP else '_half2')][s]>fl[m]
            c=x[m][s]>fl[m]
            flip=a!=b
            if m=='single':base=flip
            gap=100*(flip.astype(float)-base)
            lo,hi,_=limits((wt@gap)/wt.sum(1))
            rows.append(dict(kind=k,method=m,n=len(a),a=a.sum(),b=b.sum(),nominal=c.sum(),flips=flip.sum(),
                             flipped_pct=100*flip.mean(),vs_single_pp=gap.mean(),low=lo,high=hi,
                             nominal_to_a=(c!=a).sum(),nominal_to_b=(c!=b).sum()))
    write(OUT/'halves_summary.csv',rows)


if __name__=='__main__':
    verify('test',FRESH)
    with ProcessPoolExecutor(2) as pool:
        write(OUT/'halves.csv.gz',[r for batch in pool.map(worker,FRESH) for r in batch])
    summary()
