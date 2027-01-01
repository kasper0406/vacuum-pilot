"""Sharp screening check for the observed cuts, conservative bounds for resampled cuts."""
from report import *


def audit(tag):
    bg=load(tag,'noise')
    point,draw=floors(bg)
    y=load(tag,'trials')
    index=files(y)
    out=[]
    base='previous'
    for m in METHODS:
        cap=MIN*(1 if m in FLOOR_FIELDS else MAXR)
        c=draw[m]
        for k in KINDS:
            ix=y['kind']==k
            a=y[m][ix]
            weights=W[:,index[ix]]
            denom=weights.sum(1)
            ref=bootstrap(y[base][ix],draw[base],index[ix])
            h=a[None,:]>c[:,None]
            eff=(weights*h).sum(1)/denom
            # Lowering the first cut admits only new scores <= cap.
            # The rematched threshold can rise at most to cap.
            lo=bootstrap(a,np.maximum(c,cap),index[ix])
            possible=(y['A'][ix][None,:]<MIN)&(y['R'][ix][None,:]>c[:,None])
            if m in FLOOR_FIELDS:possible[:]=False
            hi=(weights*(h|possible)).sum(1)/denom
            assert np.all(lo<=eff) and np.all(eff<=hi)
            def limit(e):return -limits(100*(e-ref))[2]
            out.append(dict(method=m,kind=k,matched_cut=point[m],cap=cap,minimum_cut=c.min(),
                affected_vectors=(c<cap).sum(),affected_orders=REP[c<cap].sum(),all_orders=REP.sum(),
                loss95=limit(eff),loss95_best=limit(hi),loss95_worst=limit(lo)))
    write(OUT/f'{tag}_boundary.csv',out)


if __name__=='__main__':
    for tag in sys.argv[1:] or TAGS:audit(tag)
