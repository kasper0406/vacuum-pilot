"""Locate the fitted endpoint relative to the detector's label on surviving tiles."""
from validation import labels,add,load,CHECK,ROOT,OUT,banks,from_file,reference,pool,d,prior,np,csv,write,sys
from ranking import pairpow
from experiment import TAGS


def measure(tag):
    bg=add(load(tag,'noise'));gl,_=labels(tag,bg)
    cut={r['method']:float(r['floor']) for r in csv.DictReader((OUT/f'validation_{tag}_rates.csv').open())
         if r['scope']=='slides' and r['mode']=='matched'}
    zero={int(t):j for j,t in enumerate(bg['gps']) if bg['shift'][j]==0}
    out=[];b=banks();current=None
    for row in sorted(gl,key=lambda r:int(r['tile'])):
        t=int(row['tile'])
        if t not in zero:continue
        j=zero[t]
        passing=[m for m in CHECK if bg[m][j]>cut[m]]
        if not passing:continue
        gps=int(bg['file'][j]);block=int(bg['block'][j])-gps
        if current!=gps:
            x,good,known,clean,psds=from_file(gps)
            current=gps
        w=pool([psds[i] for i in reference(psds,block)])
        start=block+4*((t-gps-block-2)//4)
        y=d.windows(x[:,start*d.FS:start*d.FS+d.N])*np.exp(2j*np.pi*d.F*(t-gps-start-3))
        for m in passing:
            if m=='previous':
                p=prior.powers(y[None],w,np.concatenate(b[:2]))
                H,L=pairpow(p)
                power=np.minimum(H,L)[0]
                k,s=np.unravel_index(power.argmax(),power.shape)
                lag=p[0,1,k,s:s+11].argmax()-5
                hp=H[0,k,s];lp=L[0,k,s]
                np.testing.assert_allclose(power[k,s],bg[m][j],rtol=3e-6)
            else:
                k,s,lag=[int(bg[a][j]) for a in ('shape','sample','delay')]
                hp,lp=bg['win_H'][j],bg['win_L'][j]
            end=t+(s+lag*(row['ifo']=='L1'))/d.RATE
            out.append(dict(method=m,tile=t,ifo=row['ifo'],label=row['ml_label'],label_time=row['event_time'],
                shape=k,endpoint=end,offset_ms=1000*(end-float(row['event_time'])),H_power=hp,L_power=lp,
                rank=bg[m][j],floor=cut[m],lag=lag))
    if out:write(OUT/f'{tag}_peaks.csv',out)


if __name__=='__main__':
    for tag in sys.argv[1:] or (*TAGS,'extra'):measure(tag)
