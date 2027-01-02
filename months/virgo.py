"""Exploratory Virgo single-template check at all H1-L1 seconds over 25."""
import json
import sys
import h5py
import numpy as np
from scipy import signal,fft
from sample import RAW,RESULT,filename,inputs
from engine import s,r,d,longer
from forward import read,save
from fit import estimates
from tables import timing
from summarize_survey import secondary


def load(g,path):
    with h5py.File(path) as f:
        data = f['strain/Strain']
        assert data.attrs['Xstart']==g and data.attrs['Xspacing']==1/4096
        dq = f['quality/simple/DQmask'][:]
        inj = f['quality/injections/Injmask'][:]
        assert [v.decode() for v in f['quality/simple/DQShortnames'][:][[0,1,2,4,5]]]==list(inputs.FLAGS[:5])
        assert [v.decode() for v in f['quality/injections/InjShortnames'][:][[0,1,2,4]]]==list(inputs.FLAGS[5:])
        x = data[:]*1.e21
    valid = (dq&55==55)&(inj&23==23)&np.isfinite(x.reshape(4096,4096)).all(1)
    for t in inputs.catalog().values():
        j = int(t)-g
        if -16<=j<4096+16:
            valid[max(0,j-16):j+17] = False
    strain = signal.resample_poly(np.nan_to_num(x),1,4,window=('kaiser',8.))[None,:]
    noise = estimates(strain,valid)
    usable = {}
    for i in range(0,4096,64):
        ids = r.reference(noise,i)
        if ids and valid[i:i+64].all():
            w = r.pool([noise[j] for j in ids])[0]
            w[np.abs(d.F-50*np.round(d.F/50))<=1] = 0.
            usable[i] = w
    return strain,usable,valid


def filter_block(buf,w,h,sample):
    rate = 2048
    offsets = np.arange(-int(rate*.030),int(rate*.030)+1)
    centers = ((2+np.arange(4))*rate+int(sample)*4)[:,None]
    norm = np.sqrt(np.sum(w*abs(h)**2))
    z = fft.ifft(buf[:,0]*w*h.conj(),n=d.T*rate,norm='forward')/norm
    power = abs(z[:,centers+offsets]).reshape(60,-1)
    return power.max(axis=1),offsets[power.argmax(axis=1)]*1000./rate


def collect():
    records = [a for a in read(RESULT/'real.csv') if float(a['score'])>25]
    files = inputs.official()
    hashes,values,results = {},[],[]
    templates = np.concatenate(longer()[:3])
    for a in records:
        g,i,sec = int(a['file']),int(a['block']),int(a['second'])
        name = filename(g,'V1')
        p = RAW/name
        info = dict(file=g,second=sec,H=timing(a)[0],score=a['score'],selected=int(secondary(a)),
                    status='unavailable',peak='',offset_ms='',block_ge='',eligible='',file_ge='',fraction='')
        results.append(info)
        if name not in files:
            continue
        assert inputs.digest(p,'md5')==files[name]
        hashes[name] = inputs.digest(p)
        x,blocks,valid = load(g,p)
        if i not in blocks:
            info['status'] = 'quality' if not valid[i:i+64].all() else 'noise references'
            continue
        h = templates[int(float(a['shape']))]
        local = []
        for j,w in blocks.items():
            snr,offset = filter_block(s.windows(x,j),w,h,float(a['sample']))
            local.extend(dict(second=sec,epoch=g+j+2+k,peak=y,offset_ms=dt)
                         for k,(y,dt) in enumerate(zip(snr,offset)))
        target = next(row for row in local if row['epoch']==sec)
        ge = [row for row in local if row['peak']>=target['peak']]
        info.update(status='checked',peak=target['peak'],offset_ms=target['offset_ms'],
                    block_ge=sum(g+i<=row['epoch']<g+i+64 for row in ge),eligible=len(local),
                    file_ge=len(ge),fraction=len(ge)/len(local))
        values.extend(local)
        print(sec,info['fraction'],flush=True)
    save(RESULT/'virgo.csv',results)
    if values:
        save(RESULT/'virgo_controls.csv.gz',values)
    (RESULT/'virgo_hashes.json').write_text(json.dumps(hashes,indent=2)+'\n')


if __name__=='__main__':
    collect()
