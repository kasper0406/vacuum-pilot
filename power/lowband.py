"""Diagnostic extension of the CBC matched filter into the lower frequencies."""
from probe import *
from fit import d


def wide_weights(x,clean,ids,low):
    band=d.BAND.copy()
    try:
        d.BAND[:]=(d.F>=low)&(d.F<=400)&(abs(d.F-60*np.round(d.F/60))>1)
        return [d.weights(x[:,i*d.FS:(i+64)*d.FS],clean[i:i+64]) for i in ids]
    finally:
        d.BAND[:]=band


def wide_variants(ws,low):
    band=d.BAND.copy()
    try:
        d.BAND[:]=(d.F>=low)&(d.F<=400)&(abs(d.F-60*np.round(d.F/60))>1)
        result=list(variants(ws))
    finally:
        d.BAND[:]=band
    return result


if __name__=='__main__':
    b=analytic_bank()
    gps=TARGET[0]
    x,g,known,clean,psds=from_file(gps)
    t=known['GW190805_211137'];i=(int(t)-gps)//64*64
    ids=reference(psds,i)
    y=events(x,g,gps,t)
    for low in (24.,27.,30.):
        print('low',low)
        for tag,w in wide_variants(wide_weights(x,clean,ids,low),low):
            p=prior.powers(y,w,np.concatenate(b[3:]))
            H=p[:,0,:,5:-5];L=prior.ndimage.maximum_filter1d(p[:,1],11,axis=-1)[:,:,5:-5]
            q=H+L;ij=q.reshape(2,-1).argmax(1)
            print(tag,'weak',np.round(np.minimum(H,L).max((1,2)),1),'sum',np.round(q.max((1,2)),1),
                'atpeak',np.round(np.minimum(H,L).reshape(2,-1)[np.arange(2),ij],1),'id',ij//512,flush=True)
