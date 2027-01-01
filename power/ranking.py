"""One-second coincident matched-filter features and frozen decision rules."""
from fetch_more import ROOT,OUT,DATA,CAL,TARGET,MERGERS,RICH,FILES,IFOS,digest,filename
from probe import extensions
from analytic_test import analytic_bank
from study import d,prior,from_file,reference,events,variants,np,write,read,profiles,wave,pool,noise_pairs
from surrogate import power_law
from scipy.ndimage import maximum_filter1d

GUARD=2*np.log(360.)
MIN=11.5
MAXR=1.35
METHODS=('logs','previous','wide','weighted','glitch','ambiguity','both_min','combined','win_only')
FIELDS=('base','small','A','lognet','R','solo_H','solo_L','chi_H','chi_L','win_H','win_L',
        'old','binary','sup_base','sup_small','sup_wide','near','shape','sample','delay')
FLOOR_FIELDS=('logs','previous','wide','both_min')
INDEX={k:j for j,k in enumerate(FIELDS)}


def banks():
    b=analytic_bank()
    return [b[0],b[1],extensions(),b[3],np.concatenate(b[4:])]


def multiband(x,w,shapes,ids,times):
    # Six contiguous bins of approximately equal template power. Exact
    # per-bin norms account for notches and discrete boundaries.
    h=shapes[ids]
    out=[]
    for i in range(2):
        ps=abs(h)**2*w[i]
        ps/=ps.sum(1,keepdims=True)
        which=np.minimum(5,(6*(np.cumsum(ps,axis=1)-.5*ps)).astype(int))
        z=x[:,i]*h.conj()*w[i]*np.exp((2j*np.pi/d.RATE)*times[:,i,None]*d.F)
        z/=np.sqrt((abs(h)**2*w[i]).sum(1,keepdims=True))
        total=z.sum(1)
        chi=np.zeros(len(ids))
        for k in range(6):
            area=np.where(which==k,ps,0).sum(1)
            assert np.all(area>0)
            part=np.where(which==k,z,0).sum(1)
            chi+=abs(part-total*area)**2/area
        out.append(chi)
    return np.array(out).T


def pairpow(p):
    h=p[:,0,:,d.LAG:-d.LAG]
    l=maximum_filter1d(p[:,1],size=2*d.LAG+1,axis=-1)[:,:,d.LAG:-d.LAG]
    return h,l


def features(x,w,b):
    # Keep one shared binary pass for all three positive families.
    n=len(x);i=np.arange(n)
    v={k:np.full(n,-1.) for k in FIELDS}
    chirps=np.concatenate(b[:3])
    for start,bank in zip((0,30,66),b[:3]):
        p=prior.powers(x,w,bank)
        h,l=pairpow(p)
        a=np.minimum(h,l)
        v[{0:'base',30:'small',66:'A'}[start]]=a.max((1,2))
        if start==30:
            small_net=np.maximum(v['lognet'],(h+l).max((1,2)))
            continue
        v['lognet']=np.maximum(v['lognet'],(h+l).max((1,2)))
        if start==0:base_net=v['lognet'].copy()
        v['solo_H']=np.maximum(v['solo_H'],h.max((1,2)))
        v['solo_L']=np.maximum(v['solo_L'],l.max((1,2)))
        joint=np.minimum(MAXR*a,2*h*l/np.maximum(h+l,1.e-25))
        j,t=np.divmod(joint.reshape(n,-1).argmax(1),d.RATE)
        q=joint[i,j,t]
        best=q>v['R']
        lag=p[i[:,None],1,j[:,None],t[:,None]+np.arange(2*d.LAG+1)].argmax(1)-d.LAG
        for k,arr in [('R',q),('shape',start+j),('sample',t),('delay',lag),
                      ('win_H',h[i,j,t]),('win_L',l[i,j,t])]:
            v[k][best]=arr[best]
    v['small']=np.maximum(v['base'],v['small'])
    v['A']=np.maximum(v['base'],v['A'])
    ix=np.flatnonzero(np.maximum(v['A'],v['small'])>=MIN)
    if len(ix):
        s=v['sample'][ix].astype(int)+3*d.RATE
        ts=np.column_stack((s,s+v['delay'][ix]))
        chi=multiband(x[ix],w,chirps,v['shape'][ix].astype(int),ts)
        v['chi_H'][ix]=chi[:,0];v['chi_L'][ix]=chi[:,1]
        cut={'sup_base':v['base'][ix],'sup_small':v['small'][ix],'sup_wide':v['A'][ix],
             'near':np.maximum(12.,.65*v['A'][ix])}
        for group in (3,4):
            for start in range(0,len(b[group]),48):
                p=prior.powers(x[ix],w,b[group][start:start+48])
                h,l=pairpow(p)
                a=np.minimum(h,l);net=h+l
                best=a.max((1,2))
                v['binary'][ix]=np.maximum(v['binary'][ix],best)
                if group==3:v['old'][ix]=best
                for field,threshold in cut.items():
                    if group==3 and field!='near':continue
                    wins=np.where(a>threshold[:,None,None],net,-1.).max((1,2))
                    v[field][ix]=np.maximum(v[field][ix],wins)
    v['sup_base']=np.where(v['sup_base']<0,-1.e6,v['sup_base']-base_net)
    v['sup_small']=np.where(v['sup_small']<0,-1.e6,v['sup_small']-small_net)
    return np.stack([v[k] for k in FIELDS],axis=1)


def gates(x):
    v={k:x[:,i] for i,k in enumerate(FIELDS)}
    a=v['A'];n=v['lognet']
    def base(field):
        return (v[field]>=MIN)&(v[field]-v['old']>prior.CONTRAST)
    clean=base('A')&(v['sup_wide']-n<=GUARD)
    near=v['near']-n
    isolated=np.maximum(v['solo_H'],v['solo_L'])>7*a+12.
    separate=v['solo_H']+v['solo_L']-n>30.+.20*n
    residual=(v['chi_H']>30.+.25*v['win_H'])|(v['chi_L']>30.+.25*v['win_L'])
    glitch=isolated|separate|residual
    amb=near > -4.
    return dict(logs=base('base')&(v['sup_base']<=GUARD),
           previous=base('small')&(v['sup_small']<=GUARD),
           wide=clean,weighted=clean,glitch=clean&~glitch,ambiguity=clean&~amb,
           both_min=clean&~amb&~glitch,combined=clean&~amb&~glitch,
           win_only=clean&~glitch&(near<=0.)),(isolated,separate,residual,amb)


def ranks(x):
    g,_=gates(x)
    value={'logs':'base','previous':'small','wide':'A','both_min':'A'}
    return np.column_stack([np.where(g[k],x[:,INDEX[value.get(k,'R')]],-1.) for k in METHODS])


def screening(x,w,b,live):
    # Upper bound on A and the two comparison maxima, with no veto.
    result=[]
    for shapes in b[:3]:
        h,l=pairpow(prior.powers(x,w,shapes,2,6))
        scores=[]
        for off in d.SLIDES:
            ids=np.flatnonzero(live&np.roll(live,-off))
            if len(ids):
                joint=np.minimum(h[ids],l[(ids+off)%len(x)])
                scores.append(joint.reshape(len(ids),len(shapes),4,d.RATE).max((1,3)).ravel())
        result.append(np.concatenate(scores))
    return np.max(result,axis=0)


def background(x,w,b,live,pairs):
    ids=np.flatnonzero(screening(x,w,b,live)>=MIN-.002)
    detail=np.full((len(ids),len(FIELDS)),-1.)
    for j in range(0,len(ids),24):
        h,l,t=pairs[ids[j:j+24]].T
        y=np.stack((x[h,0],x[l,1]),axis=1)*np.exp(2j*np.pi*d.F*(t[:,None,None]-1))
        detail[j:j+24]=features(y,w,b)
    return ids,detail
