"""Diagnostic spectrograms of the three passing glitch tiles. Display only."""
import numpy as np
from scipy import signal
from detector import OUT, FS, load, IFOS
from metrics import read


def panels():
    # One tile per associated trigger, including two separate catalog IDs for
    # one L1 low-frequency blip. Preserve the full second used in the search.
    for group,gps,ifo in [('test',1246488647,'L1'),('confirm',1248243412,'H1'),
                          ('confirm',1253753329,'L1')]:
        noise = read(group,"noise")
        match=(noise['shift']==0)&(noise['gps']==gps)
        start = int(noise['file'][match].item())
        block = int(noise['block'][match].item())-start
        x,valid=load(start)
        # High-pass before short-time transforms to suppress sub-band leakage.
        sos=signal.butter(8,27,btype="highpass",fs=FS,output="sos")
        x=signal.sosfiltfilt(sos,x[IFOS.index(ifo)])
        # 96 samples per frame, 4 sample step. Use site-local medians for display.
        def spec(a):
            return signal.spectrogram(a,fs=FS,window='hann',nperseg=96,noverlap=92,nfft=256)
        ref=(block^64)*FS
        f,_,bg=spec(x[ref:ref+64*FS])
        t0=(gps-start)*FS
        f,t,d=spec(x[t0-48:t0+FS+48])
        ratio=10*np.log10(np.maximum(d/np.median(bg,axis=-1)[:,None],1e-10))
        keep=(f>=32)&(f<=400)
        np.savetxt(OUT/f"tile_{gps}.csv",np.block([[np.array([[0.]]),(t-48/FS)[None,:]],
                 [f[keep,None],ratio[keep]]]),delimiter=',',fmt='%.8g')


if __name__=="__main__":
    panels()
