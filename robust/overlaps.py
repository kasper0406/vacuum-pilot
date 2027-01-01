"""Exploratory noiseless fitting factors. The weights come only from calibration."""
from study import *
from scipy.fft import ifft

RATE=2048
N=RATE*d.T
WEIGHTS=OUT/'overlap_weights.csv'


def weights():
    if not WEIGHTS.exists():
        _,_,_,_,psds=from_file(CAL[0])
        w=pool([psds[i] for i in reference(psds,0)]).mean(axis=0)
        np.savetxt(WEIGHTS,np.c_[d.F,w/w.mean()],delimiter=',',header='frequency,weight',comments='')
    return np.loadtxt(WEIGHTS,delimiter=',',skiprows=1)[:,1]


def unit(x,w):
    y=x*np.sqrt(w)
    return y/np.linalg.norm(y,axis=-1,keepdims=True)


def overlap(x,y):
    # Positive frequencies only. Magnitude optimizes a constant phase.
    z=(x*y.conj()).astype(np.complex64)
    return abs(ifft(z,n=N,norm='forward',axis=-1,workers=3)).max(axis=-1)


def run():
    w=weights()
    cs=profiles()
    t=unit(np.concatenate(bank()[:3]),w)
    rng=np.random.default_rng(552266)
    out=[]
    for begin in range(0,512,8):
        batch=[];ref=[];pars=[]
        for i in range(begin,begin+8):
            j=3+i%4
            s,a,b,lo,hi,r=rng.uniform([1.5,1.5,-.5,32,300,.08],[13.,10.,.5,42,390,.18])
            args=(cs[j],s,a,b,lo,hi,r)
            batch.append(wave(*args)[0])
            ref.append(wave(*args,plain=True)[0])
            pars.append(dict(profile=j,start=s,a=a,beta=b,lower=lo,upper=hi,taper=r))
        x=unit(np.array(batch),w)
        known=overlap(x,unit(np.array(ref),w))
        m=overlap(x[:,None],t[None])
        for p,k,row in zip(pars,known,m):
            base=row[:30].max()
            tr=row[30:66];dense=row[66:]
            out.append(dict(**p,equal_cycles=k,base=base,transfer=max(base,tr.max()),
                dense=max(base,dense.max()),transfer_only=tr.max(),dense_only=dense.max(),
                best_t=tr.argmax(),best_d=dense.argmax()))
    write(OUT/'overlaps.csv',out)
    pairs=[]
    for i in range(3):
        for j in range(i+1,3):
            fits=overlap(t[30+i*12:42+i*12],t[30+j*12:42+j*12])
            for u,val in enumerate(fits):
                pairs.append(dict(profile=i,other=j,start=[2,12][u//6],a=[1.75,2.5,3.5,5,7,9.5][u%6],overlap=val))
    write(OUT/'degeneracy.csv',pairs)
    for k in ('equal_cycles','base','transfer','dense','transfer_only','dense_only'):
        a=np.array([r[k] for r in out])
        print(k,np.percentile(a,[5,50,95]),(a>=.97).sum())
    for s in (2,12):
        print(s,np.percentile([r['overlap'] for r in pairs if r['start']==s],[0,50,100]))


if __name__=='__main__':
    run()
