"""Log-periodic burst control on two real 32 s detector records. Run with the H and L binary paths."""
import sys
import hashlib
from pathlib import Path
import numpy as np
import jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as j

fs = 4096
n = fs * 32
f = j.fft.rfftfreq(n, 1/fs)
t = j.arange(n)/fs
edge = j.sin(j.pi/2*j.minimum(j.minimum(t,32-t),1))**2
use = (t >= 2) & (t < 30)
off = use & ((t < 15) | (t >= 18))
bank = [(a,b) for a in [1.5,2.,3.,4.,5.,6.,7.,8.,9.,10.] for b in [-0.5,0.,0.5]]

def burst(a, b):
    # Time-reversed waveform wrapped so the endpoint is at sample 0.
    tau = j.maximum((n-j.arange(n)) / fs,1/fs)
    x = j.log(a/tau/35)/j.log(350/35)
    window = j.sin(j.pi/2*j.clip(j.minimum(x,1-x)/.12,0,1))**2
    return window*(tau/.05)**b*j.cos(2*j.pi*a*j.log(tau/.05))

def spectrum(x):
    segments=x.reshape((32,fs))[j.array([i for i in range(32) if i not in (15,16,17)])]
    power = abs(j.fft.rfft(segments*j.hanning(fs)))**2
    p = j.median(power,axis=0)
    # Broaden lines by one 1-Hz bin on either side.
    p = j.maximum(p, j.maximum(j.roll(p,1),j.roll(p,-1)))
    return j.where((f>=32)&(f<=400), 1/j.interp(f,j.arange(len(p)),p), 0.)

@jax.jit
def scores(data, weights, a,b):
    # Analytic matched filter. Normalize quadratures on off-source times.
    prod = j.fft.rfft(data*edge)*weights*j.conj(j.fft.rfft(burst(a,b)))
    z = abs(j.fft.ifft(prod,n=n))
    q = z/j.sqrt(j.sum(z*z*off,axis=-1,keepdims=True)/(2*j.sum(off)))
    # Require both instruments to respond to the same template within 10 ms.
    l = jax.lax.reduce_window(q[1],-j.inf,jax.lax.max,(81,),(1,),'SAME')
    return j.minimum(q[0],l),q

def scan(data,w,tag):
    a=j.array([x for x,y in bank])
    b=j.array([y for x,y in bank])
    results=jax.lax.map(lambda ab:scores(data,w,*ab)[0],(a,b))
    maxima = results.max(0)
    windows = maxima.reshape(32,fs).max(1)
    if tag=="observed":
        np.savetxt("window_scores.csv", np.c_[np.arange(2,30),windows[2:30]],delimiter=',',header='start_s,score',comments='',fmt=['%d','%.6f'])
        np.savetxt("score_trace.csv", np.c_[np.arange(2,30,.015625),maxima.reshape(-1,64).max(1)[128:1920]],delimiter=',',header='start_s,score',comments='',fmt=['%.6f','%.6f'])
    for name, mask in [('off',off),('event',(t>=16)&(t<17))] if tag=='observed' else [('injection',off)]:
        k=int(j.argmax(j.where(mask,maxima,-1)))
        params=bank[int(j.argmax(results[:,k]))]
        _,q=scores(data,w,*params)
        li=k-40+int(j.argmax(q[1,k-40:k+41]))
        print(tag,name,'H seconds %.6f L-H ms %.3f score %.4f H %.4f L %.4f a %.1f beta %.1f'%(k/fs,1000*(li-k)/fs,maxima[k],q[0,k],q[1,li],*params))
        if tag=='injected':
            assert abs(k/fs-8.5)<.004
    return maxima

if __name__=="__main__":
    files=[Path(p).read_bytes() for p in sys.argv[1:]]
    for raw in files: print("SHA256",hashlib.sha256(raw).hexdigest())
    data=j.asarray(np.stack([np.frombuffer(raw,'<f8') for raw in files]))*1e21
    assert data.shape==(2,n) and j.all(j.isfinite(data))
    w=j.stack([spectrum(x) for x in data])
    scan(data,w,'observed')
    model=burst(4.,0.)
    inj=j.stack([j.roll(model,34816),-j.roll(model,34816-28)])*.8
    scan(data+inj,w,'injected')
