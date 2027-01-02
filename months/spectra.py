"""Descriptive short-time power around the primary peak in calibrated H1 and L1 data."""
import sys
import numpy as np
from scipy import signal
from sample import RESULT
from inspect_hits import snapshot
from forward import read,d,save


def extract():
    a = read(RESULT/'real.csv')[0]
    g,i = int(a['file']),int(a['block'])
    t = int(a['second'])-g-i+float(a['sample'])/d.RATE
    with np.load(snapshot(g,i)) as f:
        x = f['x']
    f,ts,z = signal.spectrogram(x,d.FS,window='hann',nperseg=64,noverlap=60,nfft=128,
                                 scaling='density',detrend=False,axis=-1)
    # Normalize by the median power at each frequency in this 64 s stretch.
    p = 10*np.log10(np.maximum(z/np.median(z,axis=-1,keepdims=True),1.e-12))
    rows = []
    for j in np.flatnonzero((ts-t>=-.8)&(ts-t<=1.)):
        for k in np.flatnonzero((f>=32)&(f<=400)):
            rows.append(dict(ms=(ts[j]-t)*1000,hz=f[k],Hanford=p[0,k,j],Livingston=p[1,k,j]))
    save(RESULT/'spectra.csv.gz',rows)


if __name__=='__main__':
    extract()
