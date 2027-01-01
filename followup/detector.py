"""Frozen two-band classifier, 1 s trial grid, 8 s FFT buffers."""
import csv
import json
from pathlib import Path
import numpy as np
from scipy import fft, ndimage, signal
import h5py
import lal
import lalsimulation as ls

from fetch import DATA, CAL, TEST, HERE, IFOS

OUT = HERE / "results"
OUT.mkdir(exist_ok=True)
FS, RATE, T, LAG = 1024, 512, 8, 5
N = FS*T
F = fft.rfftfreq(N, 1/FS)
BAND = (F >= 32) & (F <= 400) & (np.abs(F - 60*np.round(F/60)) > 1)
CUT = 100*T
LEVELS = (8,12,20)
SLIDES = (0,2,3,4,5,6,7,8)
SEED = 3902027


def binary(mass, ratio, spin, inj):
    m = mass*lal.MSUN_SI/(1+ratio)
    hp, _ = ls.SimInspiralChooseFDWaveform(
        m, m*ratio, 0., 0., spin, 0., 0., spin, 1e8*lal.PC_SI, 0., 0., 0., 0., 0.,
        1/T, 24., FS/2, 32., lal.CreateDict(), ls.IMRPhenomXAS if inj else ls.IMRPhenomD)
    return hp.data.data.copy()*1e21


def logchirp(a, beta, taper=.12, lower=35., upper=350.):
    tau = (N-np.arange(N))/FS
    x = np.log(a/tau/lower)/np.log(upper/lower)
    window = np.sin(np.pi/2*np.clip(np.minimum(x,1-x)/taper,0,1))**2
    return fft.rfft(window*(tau/.05)**beta*np.cos(2*np.pi*a*np.log(tau/.05)))/FS


def bank():
    logs = [logchirp(a,b) for a in [1.5,2.,3.,4.,5.,6.,7.,8.,9.,10.] for b in (-.5,0.,.5)]
    bbhs = [binary(m,1.,s,False) for m in np.geomspace(32,105,10) for s in (-.35,0.,.35)]
    return np.array(logs+bbhs)


def load(gps):
    channels, flags = [], []
    for d in IFOS:
        path = DATA / f"{d[0]}-{d}_GWOSC_O3a_4KHZ_R1-{gps}-4096.hdf5"
        with h5py.File(path) as f:
            s = f["strain/Strain"]
            if s.attrs["Xstart"] != gps or s.attrs["Xspacing"] != 1/4096:
                raise ValueError(path)
            x = s[:]*1e21
            dq = f["quality/simple/DQmask"][:]
            inj = f["quality/injections/Injmask"][:]
            valid = (dq & 55 == 55) & (inj & 23 == 23)
            valid &= np.isfinite(x.reshape(4096,4096)).all(axis=1)
            flags.append(valid)
            channels.append(signal.resample_poly(np.nan_to_num(x),1,4,window=('kaiser',8.)))
    return np.stack(channels), flags[0] & flags[1]


def weights(chunk, valid):
    # Median 4 s periodograms from a separate 64 s stretch, 50% overlap.
    ok = np.lib.stride_tricks.sliding_window_view(valid,4)[::2].all(axis=1)
    if ok.sum() < 12:
        return None
    h = np.hanning(4*FS)
    y = np.lib.stride_tricks.sliding_window_view(chunk,4*FS,axis=1)[:,::2*FS][:,ok]
    psd = np.median(abs(fft.rfft(y*h, n=N))**2,axis=1)*2/(FS*(h@h)*np.log(2))
    psd = ndimage.maximum_filter1d(psd, size=5, axis=1)
    return 4/T * BAND[None,:]/psd


def inject(x, w, seed):
    rng = np.random.default_rng(seed)
    signals = []
    params = []
    for i in range(len(x)):
        mass, ratio, spin = rng.uniform([35,.5,-.3],[100,1.,.3])
        a,b,taper,fmin,fmax = rng.uniform([1.5,-.5,.08,32,300],[10.,.5,.18,42,390])
        phi = rng.uniform(0,2*np.pi,2)
        relative = np.exp(rng.uniform(-.7,.7))
        lag = rng.uniform(-.0095,.0095)
        when = rng.uniform(3.35,3.65)
        snr = rng.choice(LEVELS)
        response = np.array([1.,relative])[:,None] * np.exp(
            1j*phi[:,None] - 2j*np.pi*F*np.array([when,when+lag])[:,None])
        models = np.array([logchirp(a,b,taper,fmin,fmax), binary(mass,ratio,spin,True)])
        h = models[:,None,:]*response
        norm = np.sqrt(np.sum(w*abs(h)**2,axis=(1,2),keepdims=True))
        signals.append(snr*h/norm)
        params.append(dict(snr=snr, mass=mass, ratio=ratio, spin=spin, a=a, beta=b,
                           taper=taper, lower=fmin, upper=fmax, H_phase=phi[0], L_phase=phi[1],
                           relative=relative, lag=lag, epoch=when-3))
    log, bbh = np.stack(signals,axis=1)
    return np.concatenate([x+log,x+bbh]),params


def matched(x, w, shapes, keep):
    # FFT of positive frequencies only. A free complex response is fitted per detector.
    # No alias of complex Fourier bins through 400 Hz on a 512 Hz complex lag grid.
    norm = np.array([w[:,:cut] @ (abs(shapes[:,:cut])**2).T for cut in (CUT,len(F))])
    data = x[:,:,:RATE*T].astype(np.complex64)
    filters = (w[:,None,:RATE*T]*shapes[None,:,:RATE*T].conj()).astype(np.complex64)
    low, full = [], []
    region = slice(keep[0]*RATE-LAG, keep[1]*RATE+LAG)
    for start in range(0,len(data),4):
        prod = data[start:start+4,:,None,:]*filters
        full.append(fft.ifft(prod,workers=4,norm="forward")[...,region].copy())
        prod[...,CUT:] = 0.
        low.append(fft.ifft(prod,workers=4,norm="forward")[...,region].copy())
    return np.concatenate(low),np.concatenate(full),norm


def classify(x, w, shapes, shifts=(0,), keep=(2,6)):
    lo, full, norm = matched(x,w,shapes,keep)
    ntiles = keep[1]-keep[0]
    count = len(x)
    rows = {}
    for band,z in enumerate([lo,full]):
        power = np.square(np.abs(z))/norm[band].astype(np.float32)[None,:,:,None]
        h = power[:,0,:,LAG:-LAG]
        l = ndimage.maximum_filter1d(power[:,1],size=2*LAG+1,axis=-1)[:,:,LAG:-LAG]
        for offset in shifts:
            # One shift is one 4 s buffer stride. Roll within each 64 s block.
            idx = (np.arange(count)+offset)%count
            joint = np.minimum(h,l[idx]).reshape(count,2,30,ntiles,RATE)
            flat = joint.transpose(0,1,3,2,4).reshape(count,2,ntiles,-1)
            # For an L-limited plateau, choose the loudest compatible H
            # sample rather than the earliest sample with the same minimum.
            peak = flat.max(-1, keepdims=True)
            total = (h+l[idx]).reshape(count,2,30,ntiles,RATE).transpose(0,1,3,2,4)
            winner = np.where(flat == peak, total.reshape(flat.shape), -1).argmax(-1)
            score = np.take_along_axis(flat,winner[...,None],axis=-1)[...,0]
            bucket = rows.setdefault(offset,{})
            if band:
                bucket["full_log"] = score[:,0]
                bucket["full_bbh"] = score[:,1]
                bucket["full_contrast"] = score[:,0]-score[:,1]
                continue
            t = winner%RATE+LAG+np.arange(ntiles)*RATE
            j = winner//RATE+np.arange(2)[None,:,None]*30
            i = np.arange(count)[:,None,None]
            arg = t[...,None]+np.arange(-LAG,LAG+1)
            td = power[idx[:,None,None,None],1,j[...,None],arg].argmax(-1)-LAG
            delta, predicted, net = [], [], []
            for d, samples, lag in [(0,i,t),(1,idx[:,None,None],t+td)]:
                low = lo[samples,d,j,lag].astype(complex)
                high = full[samples,d,j,lag].astype(complex)-low
                coeff = low/norm[0,d,j]
                imp = 2*(np.conj(coeff)*high).real-abs(coeff)**2*(norm[1,d,j]-norm[0,d,j])
                delta.append(imp)
                predicted.append(abs(coeff)**2*norm[1,d,j])
                net.append(imp+abs(coeff)**2*norm[0,d,j])
            gain = sum(delta)
            bucket["binary_only"] = -gain[:,1]/np.maximum(sum(predicted)[:,1],1e-30)
            bucket["split_contrast"] = gain[:,0]-gain[:,1]
            bucket["search"] = np.minimum(net[0][:,0],net[1][:,0])-np.maximum(0,gain[:,1])/2
            for b,key in enumerate(["log","bbh"]):
                bucket["high_"+key] = gain[:,b]
                bucket["low_"+key] = score[:,b]
                bucket["t_"+key] = (t[:,b]-LAG)%RATE/RATE
                bucket["index_"+key] = j[:,b]-30*b
                bucket["delay_"+key] = td[:,b]/RATE
    return rows


def events():
    return {e['commonName']:e["GPS"] for e in json.loads((DATA/"events.json").read_text())["events"].values()}


def windows(x):
    return fft.rfft(x*signal.windows.tukey(N,alpha=.25),axis=-1)/FS


def records(gps, shapes):
    strain, good = load(gps)
    known = {name:t for name,t in events().items() if gps<=t<gps+4096}
    clean = good.copy()
    for t in known.values():
        clean[max(0,int(t)-gps-8):int(t)-gps+9] = False
    # Keep DQ and event masks on all eight seconds of every buffer.
    output = {"noise":[], "injections":[], "events":[]}
    def values(table,i,t):
        return {key:float(v[i,t]) for key,v in table.items()}
    for block in range(0,4096,64):
        other = block ^ 64
        w = weights(strain[:,other*FS:(other+64)*FS],clean[other:other+64])
        if w is None:
            continue
        starts = block+np.arange(0,60,4)
        live = np.array([clean[i:i+8].all() for i in starts])
        x = windows(np.stack([strain[:,i*FS:(i+8)*FS] for i in starts]))
        # No information passes between buffers during filtering. Invalid
        # records and all pairs using one are removed from the output.
        background = classify(x,w,shapes,SLIDES)
        for offset,table in background.items():
            for i in np.flatnonzero(live & np.roll(live,-offset)):
                k = (i+offset)%len(x)
                for t in range(4):
                    output["noise"].append(dict(gps=gps+starts[i]+2+t, file=gps,
                        block=gps+block, shift=int(starts[k]-starts[i]), **values(table,i,t)))
        simulated, params = inject(x,w,SEED+gps+block)
        trial = classify(simulated,w,shapes,keep=(3,4))[0]
        for j, kind in enumerate(("log","binary")):
            for i in np.flatnonzero(live):
                output["injections"].append(dict(gps=gps+starts[i]+3, file=gps, block=gps+block,
                    kind=kind, **params[i], **values(trial,i+j*len(x),0)))
        for name,epoch in known.items():
            if block <= epoch-gps < block+64:
                start = round((epoch-gps-3.5)*FS)
                if start<0 or start+N>4096*FS or not good[start//FS:(start+N+FS-1)//FS].all():
                    continue
                # Always use the other half of a 128 s interval, excluding
                # the event guard from its PSD even near a boundary.
                event = windows(strain[:,start:start+N])[None]
                scores = classify(event,w,shapes,keep=(3,4))[0]
                output["events"].append(dict(event=name,epoch=epoch,gps=gps+start/FS+3,
                                             file=gps, **values(scores,0,0)))
    return output


def save(name, rows):
    import gzip
    if not rows:
        raise ValueError(f"No valid trials for {name}")
    path = OUT/name
    with (gzip.open(path,"wt",newline="") if name.endswith('.gz') else path.open('w',newline="")) as f:
        writer=csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def run(group):
    files = {"cal":CAL,"test":TEST}[group]
    shapes = bank()
    combined = {"noise":[], "injections":[], "events":[]}
    for gps in files:
        result = records(gps,shapes)
        print(gps,{k:len(v) for k,v in result.items()},flush=True)
        for k,v in result.items():
            combined[k].extend(v)
    for k,v in combined.items():
        save(f"{group}_{k}.csv" + ("" if k=="events" else ".gz"),v)


if __name__=="__main__":
    import sys
    run(sys.argv[1])
