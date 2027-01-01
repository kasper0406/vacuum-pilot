"""Development only. Check which fit wins in the design window."""
from fetch_more import TARGET,ROOT,OUT
from study import d,prior,from_file,reference,events,variants,np
from surrogate import power_law
from analytic_test import analytic_bank


def extensions():
    return np.array([power_law(p,a) for p in (1.,1.3,1.6,1.9) for a in np.geomspace(1.5,10,18)])


def inspect():
    b=analytic_bank()
    for gps,name in zip(TARGET,['GW190805_211137','GW190706_222641']):
        x,g,known,clean,psds=from_file(gps)
        t=known[name];i=(int(t)-gps)//64*64
        ids=reference(psds,i)
        y=events(x,g,gps,t)
        banks=[b[0],b[1],extensions(),b[3],np.concatenate(b[4:])]
        for tag,w in variants([psds[i] for i in ids]):
            vals=[]
            for h in banks:
                p=prior.powers(y,w,h)
                H=p[:,0,:,5:-5];L=prior.ndimage.maximum_filter1d(p[:,1],11,axis=-1)[:,:,5:-5]
                q=H+L;ij=q.reshape(2,-1).argmax(1)
                vals.append([np.minimum(H,L).max((1,2)),q.max((1,2)), np.minimum(H,L).reshape(2,-1)[np.arange(2),ij],p.max((1,2,3))])
            a=np.array(vals);c=a[:3].max(0);z=a[3:].max(0)
            print(name,tag,'min',np.round(c[0],1),'net',np.round(c[1],1),'binary-adv',np.round(z[1]-c[1],1),'binary min',np.round(z[0],1),'at peak',np.round(a[4,2],1),'1site',np.round(c[3],1),flush=True)
            if tag=='all':print(a[:,:,0])
if __name__=='__main__': inspect()
