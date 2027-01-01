"""Post hoc failure analysis only. These extra templates never enter calibrated scores."""
from study import *
from scipy.stats import qmc
from scipy.ndimage import maximum_filter1d
from scipy.fft import ifft
from fit import PENALTY


def cases():
    cases=[]
    for gps in (d.TEST[0],1249071104):
        x,good,known,clean,psds=from_file(gps)
        for key,t in known.items():
            block=(int(t)-gps)//64*64
            ws=[psds[i] for i in reference(psds,block)]
            cases.append((key,events(x,good,gps,t)[0],pool(ws)))
        if gps==1249071104:
            block=1249073792-gps
            ws=[psds[i] for i in reference(psds,block)]
            starts=block+np.arange(0,60,4)
            live=np.array([clean[i:i+8].all() for i in starts])
            buf=d.windows(np.stack([x[:,i*d.FS:i*d.FS+d.N] for i in starts]))
            trials,pars=make_trials(buf,ws[0],live,profiles(),SEED+gps+block)
            j=next(j for j,p in enumerate(pars) if p['buffer']==0 and p['kind']=='log')
            cases.append(('lost_log',trials[j],pool(ws)))
    return cases


def inspect(x,w,bank,rate):
    lag=d.LAG*rate//d.RATE
    stats=[]
    for j in range(0,len(bank),32):
        h=bank[j:j+32]
        norm=w@(abs(h)**2).T
        z=ifft(((x*w)[:,None,:4096]*h[None,:,:4096].conj()).astype(np.complex64),n=rate*8,axis=-1,norm='forward',workers=3)
        p=abs(z[...,3*rate-lag:4*rate+lag])**2/norm[...,None]
        h=p[0,:,lag:-lag]
        l=maximum_filter1d(p[1],size=2*lag+1,axis=-1)[:,lag:-lag]
        stats.append(np.stack((np.minimum(h,l),h+l),axis=-1))
    return np.concatenate(stats)


def run():
    b=bank()
    params=qmc.scale(qmc.Sobol(d=3,scramble=True,seed=42177).random_base2(12),[32,.25,-.7],[260,1,.7])
    more=np.stack([d.binary(m,q,s,False) for m,q,s in params])
    groups=[('log',b[0]),('clock',b[1]),('dense',b[2]),('binary30',b[3]),
            ('added360',np.concatenate(b[4:])),('additional4096',more)]
    results=[]
    for name,x,w in cases():
        for rate in (512,2048):
            for family,shapes in groups:
                z=inspect(x,w,shapes,rate)
                weak=z[:,:,0];total=z[:,:,1]
                if family=='log':
                    L=weak.max();N=total.max()
                i,t=np.unravel_index(weak.argmax(),weak.shape)
                support=np.where(weak>L,total,-1.).max()
                results.append(dict(case=name,rate=rate,model=family,weak=weak.max(),summed=total.max(),
                    winner=i,offset=t/rate-.5,sum_at_best=total[i,t],qualified_sum=support,
                    veto_excess=support-N-PENALTY if support>=0 else ''))
                print(name,rate,family,round(weak.max(),2),round(total.max(),2),round(support,2),round(t/rate-.5,4))
    write(OUT/'diagnosis.csv',results)


if __name__=='__main__':
    run()
