"""One-second coincident scores, using the existing search and timing shapes."""
from data import HERE,OUT,OLD,DATA,FRESH,CAL,digest
from family import d,shapes,profiles,wave
import numpy as np
import scoring as prior
from scipy import ndimage

MIN_POWER=11.5
NAMES=('log','transfer','dense','old','mass','more')
METHODS=('single','any','pool','robust','transfer','dense')
PENALTY=2*np.log(360.)



def bank():
    b=prior.templates()
    t,c,_=shapes(profiles())
    return [b[0],t,c,b[1],b[2],np.concatenate(b[3:])]


def estimates(strain,ok):
    out={}
    for i in range(0,4096,64):
        w=d.weights(strain[:,i*d.FS:(i+64)*d.FS],ok[i:i+64])
        if w is not None:
            out[i]=w
    return out


def pool(ws):
    # Median of the estimated, broadened PSDs. Not a median of their inverses.
    w=np.zeros_like(ws[0])
    w[:,d.BAND]=1/np.median(np.stack([1/z[:,d.BAND] for z in ws]),axis=0)
    return w


def reference(psds,i):
    ix=sorted((j for j in psds if j!=i and abs(i-j)<=12*64),key=lambda j:(abs(j-i),j))[:8]
    if len(ix)!=8 or (i^64) not in ix:
        return None
    return [i^64]+[j for j in ix if j!=(i^64)]


def match(x,w,shapes):
    best=np.full((len(x),3),-1.)
    for start in range(0,len(shapes),48):
        p=prior.powers(x,w,shapes[start:start+48])
        z,net,atwin,_=prior.peak(p)
        mask=z>best[:,0]
        best[mask,0]=z[mask];best[mask,2]=atwin[mask]
        best[:,1]=np.maximum(best[:,1],net)
    return best


def score(x,w,b,old=False):
    """Compute sufficient scores. For each family retain the largest binary sum
    subject to BOTH site powers exceeding the winning log minimum."""
    a=np.full((len(x),7,3),-1.)
    for k in ([0,3] if old else range(4)):
        a[:,k]=match(x,w,b[k])
    ids=np.flatnonzero(a[:,:3,0].max(axis=1)>=MIN_POWER)
    if not len(ids):
        return a
    z=x[ids]
    floors=np.maximum(a[ids,:3,0],a[ids,0:1,0])
    for k in (4,5):
        for start in range(0,len(b[k]),48):
            p=prior.powers(z,w,b[k][start:start+48])
            h=p[:,0,:,d.LAG:-d.LAG]
            l=ndimage.maximum_filter1d(p[:,1],size=2*d.LAG+1,axis=-1)[:,:,d.LAG:-d.LAG]
            weak=np.minimum(h,l).reshape(len(p),-1)
            net=(h+l).reshape(len(p),-1)
            i=np.arange(len(p)); j=weak.argmax(1)
            winner=weak[i,j]>a[ids,k,0]
            a[ids[winner],k,0]=weak[i,j][winner]
            a[ids[winner],k,2]=net[i,j][winner]
            a[ids,k,1]=np.maximum(a[ids,k,1],net.max(1))
            for col in range(1 if old else 3):
                support=np.where(weak>floors[:,col,None],net,-1.).max(1)
                a[ids,6,col]=np.maximum(a[ids,6,col],support)
    return a


def decision(a,kind):
    k={'transfer':1,'dense':2}.get(kind,0)
    log=np.maximum(a[:,0,0],a[:,k,0])
    net=np.maximum(a[:,0,1],a[:,k,1])
    good=(log>=MIN_POWER)&(log-a[:,3,0]>prior.CONTRAST)
    if kind in ('single','pool'):
        extra=np.where((a[:,4,0]>=a[:,5,0])[:,None],a[:,4],a[:,5])
        veto=(extra[:,0]>log)&(extra[:,2]-net>PENALTY)
    else:
        veto=a[:,6,k]-net>PENALTY
    return np.where(good&~veto,log,-1.)


def from_file(gps):
    x,good=d.load(gps)
    known={n:t for n,t in d.events().items() if gps<=t<gps+4096}
    clean=good.copy()
    for t in known.values():
        clean[max(0,int(t)-gps-8):int(t)-gps+9]=False
    return x,good,known,clean,estimates(x,clean)


def events(x,good,gps,t):
    sec=int(t)-gps
    block=sec//64*64
    start=round((t-gps-3.5)*d.FS)
    if start<0 or start+d.N>x.shape[1] or not good[start//d.FS:(start+d.N+d.FS-1)//d.FS].all():
        return None
    y=d.windows(x[:,start:start+d.N])
    native=block+4*((sec-block-2)//4)
    tile=sec-native
    if not 2<=tile<=5 or not good[native:native+8].all():
        return y[None]
    return np.stack((y,d.windows(x[:,native*d.FS:native*d.FS+d.N])*np.exp(2j*np.pi*d.F*(tile-3))))


def variants(ws):
    yield 'all',pool(ws)
    for j,w in enumerate(ws):
        yield 'one'+str(j),w
        yield 'omit'+str(j),pool(ws[:j]+ws[j+1:])
    yield 'half1',pool(ws[:4])
    yield 'half2',pool(ws[4:])


if __name__=='__main__':
    gps=d.TEST[0]
    x,g,known,clean,psds=from_file(gps)
    t=known['GW190706_222641']
    ix=reference(psds,(int(t)-gps)//64*64)
    b=bank()
    for tag,w in variants([psds[i] for i in ix]):
        a=score(events(x,g,gps,t),w,b)
        print(tag,np.round(a[:,4,2]-a[:,0,1],2),*[np.round(decision(a,k),1) for k in METHODS[1:]])
