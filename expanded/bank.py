"""Full-band searches on a common time, lag and frequency grid."""
import numpy as np
from scipy import fft, ndimage
from fresh import HERE
import detector as d

# Legacy templates occupy the first 30 binary indices. Add mass extension,
# unequal masses and spins, and a denser lower mass grid in separate groups.
def parameters():
    old=[(m,1.,s) for m in np.geomspace(32,105,10) for s in (-.35,0.,.35)]
    mass=[(m,1.,s) for m in np.arange(110,261,10) for s in (-.35,0.,.35)]
    high=[(m,q,s) for m in np.arange(110,261,10) for q in (1.,.6,.3)
          for s in (-.7,-.35,0.,.35,.7) if (m,q,s) not in mass]
    low=[(m,q,s) for m in np.geomspace(32,105,10) for q in (1.,.6,.3)
          for s in (-.7,-.35,0.,.35,.7) if (m,q,s) not in old]
    return [old,mass,high,low]


def templates():
    return [d.bank()[:30]]+[np.stack([d.binary(m,q,s,False) for m,q,s in p]) for p in parameters()]


def score(x,w,shapes,start=3,end=4,shifts=(0,)):
    """Maximum of the weaker power over shape, common time, and intersite lag.
    Return score and winning shape index per H buffer, slide and 1 s tile.
    """
    r=d.RATE
    n=r*d.T
    region=slice(start*r-d.LAG,end*r+d.LAG)
    data=x[:,:,:n].astype(np.complex64)
    norms=(w @ (abs(shapes)**2).T).astype(np.float32)
    filters=(w[:,None,:n]*shapes[None,:,:n].conj()).astype(np.complex64)
    powers=[]
    for i in range(0,len(data),4):
        prod=data[i:i+4,:,None,:]*filters
        z=fft.ifft(prod,workers=4,norm="forward")[...,region]
        powers.append(np.square(np.abs(z))/norms[None,:,:,None])
    p=np.concatenate(powers)
    h=p[:,0,:,d.LAG:-d.LAG]
    l=ndimage.maximum_filter1d(p[:,1],size=2*d.LAG+1,axis=-1)[:,:,d.LAG:-d.LAG]
    v=[]
    for off in shifts:
        a=np.minimum(h,np.roll(l,-off,axis=0))
        v.append(a.reshape(len(data),len(shapes),end-start,r).max(-1))
    v=np.stack(v,axis=1)
    return v.max(2),v.argmax(2)


def target():
    gps=d.TEST[0]
    x,g=d.load(gps)
    t=d.events()['GW190706_222641']
    start=round((t-gps-3.5)*d.FS)
    assert g[start//d.FS:(start+d.N+d.FS-1)//d.FS].all()
    g[int(t)-gps-8:int(t)-gps+9]=False
    other=(int(t-gps)//64*64)^64
    w=d.weights(x[:,other*d.FS:(other+64)*d.FS],g[other:other+64])
    y=d.windows(x[:,start:start+d.N])[None]
    return y,w


if __name__=="__main__":
    y,w=target()
    for i,b in enumerate(templates()):
        z,j=score(y,w,b)
        print(i,len(b),z.item(),j.item(),parameters()[i-1][j.item()] if i else '')
