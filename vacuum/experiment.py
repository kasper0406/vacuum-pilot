"""Dimensionless plane vacuum waves. Run from this directory."""
import jax
jax.config.update('jax_enable_x64', True)
import jax.numpy as j
import numpy as np
from functools import partial

def integrate(rhs,start,L,n):
    h=L/n
    def step(y,i):
        x=i*h
        a=rhs(x,y)
        b=rhs(x+h/2,y+h*a/2)
        c=rhs(x+h/2,y+h*b/2)
        d=rhs(x+h,y+h*c)
        z=y+h*(a+2*b+2*c+d)/6
        return z,z
    return j.concatenate([start[None],jax.lax.scan(step,start,j.arange(n))[1]])

@partial(jax.jit,static_argnums=(1,))
def optics(w,n):
    def rhs(u,y):
        return j.stack([y[1],w*j.cos(w*u)*j.array([1.,-1.])*y[0]])
    return integrate(rhs,j.array([[1.,1.],[0.,0.]]),4.,n)

def packet(x,amp):
    s=x/.65
    t=j.clip(s*(1-s),1e-10,1.)
    return amp*j.exp(4.-1./t)*j.sin(8*j.pi*s)

@partial(jax.jit,static_argnums=(0,))
def incoming(n,a):
    # Affine null gauge. Vacuum constraint on either edge.
    def rhs(u,y):
        return j.array([y[1],-.25*jax.grad(packet)(u,a)**2*y[0]])
    r=integrate(rhs,j.array([1.,0.]),1.,n)[:,0]
    return r**2,packet(j.arange(n+1)/n,a)

@jax.jit
def collide(f,p,g,q):
    # Vectorized diamond rule on constant u+v fronts.
    n=len(p)-1
    i=j.arange(n+1)
    def step(state,k):
        older,prev=state
        l=j.clip(k-i,1,n)
        m=j.maximum(i,1)
        lo=older[:,m-1]
        left=prev[:,m-1]
        down=prev[:,m]
        df=f[m]-f[m-1]
        dg=g[l]-g[l-1]
        R=(f[m]+f[m-1]+g[l]+g[l-1])/2-1
        # Solve midpoint equation for new corner V.
        V=left[0]+down[0]-lo[0]-(df*(left[0]-lo[0])+dg*(down[0]-lo[0]))/(2*R+(df+dg)/2)
        du=(V-left[0]+down[0]-lo[0])/2
        dv=(V-down[0]+left[0]-lo[0])/2
        M=left[1]+down[1]-lo[1]+.5*(du*dv-df*dg/R**2)
        z=j.where(i==0,j.stack([q[l],j.zeros_like(V)]),
                  j.where(i==k,j.stack([p,j.zeros_like(V)]),j.stack([V,M])))
        z=j.where((i<=k)&(k-i<=n),z,0.)
        return (prev,z),z
    start=j.zeros((2,n+1))
    out=jax.lax.scan(step,(start,start),j.arange(1,2*n+1))[1]
    d=j.concatenate([start[None],out])
    return d[i[:,None]+i[None,:],:,i[:,None]].transpose(2,0,1)

def diagnostics(R,V,M,L):
    # Warped-product curvature in ds²=-2exp(-M)du dv + exp(2X)dx²+exp(2Y)dy².
    h=L/(len(R)-1)
    grad=lambda x:np.gradient(x,h,edge_order=2)
    Mu,Mv=grad(M)
    Kuv=grad(Mu)[1]**2
    cu=cv=0.
    slopes=[]
    for X in [(.5*np.log(R)+.5*V),(.5*np.log(R)-.5*V)]:
        u,v=grad(X)
        Huu,Huv=grad(u)
        Huu+=u*u+Mu*u
        Huv+=u*v
        Hvv=grad(v)[1]+v*v+Mv*v
        Kuv+=2*(Huu*Hvv+Huv**2)
        cu+=Huu
        cv+=Hvv
        slopes.append((u,v))
    (a,b),(c,d)=slopes
    K=4*np.exp(2*M)*(Kuv+(a*d+b*c)**2)
    return K,np.maximum(abs(cu),abs(cv))

def run(n,amp=None,sign=1):
    if amp is None:
        u=np.linspace(0,.66,n+1)
        f,p=1-u*u,2*np.arctanh(u)
    else:
        u=np.linspace(0,1,n+1)
        f,p=map(np.asarray,incoming(n,amp))
    R=f[:,None]+f[None,:]-1
    assert R.min()>0
    V,M=map(np.asarray,collide(*map(j.asarray,(f,p,f,sign*p))))
    K,C=diagnostics(R,V,M,u[-1])
    if amp is None:
        x=u[:,None];y=u[None,:]
        a=np.sqrt(1-x*x);b=np.sqrt(1-y*y)
        ve=2*(np.arctanh(y/a)+np.arctanh(x/b))
        me=np.log(a*b*(x*y+a*b)**2/R**1.5)
        print('KP',n,'max V,M error',np.max(abs(V-ve)),np.max(abs(M-me)))
    else:
        print('packet',n,amp,sign,'R_end',R[-1,-1],'V_mid',V[n//2,n//2],
              'K(.95,.95)',K[round(.95*n),round(.95*n)],'max interior Ricci_uu/vv R>.25',C[2:-2,2:-2][R[2:-2,2:-2]>.25].max())
    return u,R,V,M,K,C

if __name__=='__main__':
    print(jax.__version__,jax.devices())
    for w in [8,16,32,64,128]:
        for n in [8192,16384]:
            y=np.asarray(optics(float(w),n))
            x=np.linspace(0,4,n+1)
            err=np.max(abs(y[:,0]-np.cos(x[:,None]/np.sqrt(2))))
            crossings=[x[np.where(ax<0)[0][0]] for ax in y[:,0].T]
            print('wave',w,n,'max axis error',err,'first negative samples',*crossings)
    lo,hi=.0,.15
    for _ in range(34):
        a=(lo+hi)/2
        if float(incoming(1280,a)[0][-1])>.525: lo=a
        else: hi=a
    for n in [160,320,640,1280]:
        run(n)
        for sign in [1,-1]:
            u,R,V,M,K,C=run(n,a,sign)
            if n==1280: np.savez_compressed('grid%d.npz'%sign,u=u,R=R,V=V,M=M,K=K,C=C)
    for factor in [.97,1.02]:
        run(640,a*factor)
