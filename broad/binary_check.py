"""Can ordinary mergers pass the two waveform banks at equal shifted counts?"""
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import sys
from inputs import RESULT
from forward import s,r,d,rad,banks,save,read
from run_search import masks,part
from long_sweeps import longer,PROBE

BANDS = (('light',35.,100.,.5,-.3),('heavy',105.,260.,.25,-.6))
LEVELS = (8,12,20)


def model(mass,ratio,spin,cosi,phase):
    m1 = mass*d.lal.MSUN_SI/(1+ratio)
    plus,cross = d.ls.SimInspiralChooseFDWaveform(
        m1,m1*ratio,0.,0.,spin,0.,0.,spin,1e8*d.lal.PC_SI,np.arccos(cosi),
        phase,0.,0.,0.,1/d.T,24.,d.FS/2,32.,d.lal.CreateDict(),d.ls.IMRPhenomXAS)
    return 1e21*np.stack([plus.data.data,cross.data.data])


def worker(g):
    x,blocks,_ = masks(g)
    rows = []
    rng = np.random.default_rng([390202718,g])
    for a in read(part('placements',g)):
        trial = int(a['trial'])
        sec = int(a['second'])
        i = (sec-g)//64*64
        index = np.array([sec-g-i-2])
        w = r.pool(blocks[i])
        noise = s.recenter(s.windows(x,i),index,index)
        resp,lag = rad.antenna(sec+.5,*[float(a[k]) for k in ('ra','dec','psi')])
        times = (3.5+np.array([0.,lag]))[:,None]
        cosi,phase = float(a['cosi']),float(a['phase'])
        injected = []
        params = []
        for tag,lo,hi,qmin,smin in BANDS:
            mass,ratio,spin = rng.uniform([lo,qmin,smin],[hi,1.,.6])
            h = model(mass,ratio,spin,cosi,phase)
            z = (resp@h)*np.exp(-2j*np.pi*d.F*times)
            z /= np.sqrt((w*abs(z)**2).sum())
            for level in LEVELS:
                injected.append(z*level)
                params.append(dict(file=g,trial=trial,second=sec,kind=tag,mass=mass,
                                   ratio=ratio,spin=spin,snr=level))
        batch = np.concatenate([noise,noise+np.stack(injected)])
        for n,b in [(174,banks()[1]),(302,longer())]:
            _,scores = s.score(batch,w,b)
            for q,v in zip(params,scores[1:]):
                q['pre'+str(n)] = scores[0]
                q['score'+str(n)] = v
        rows.extend(params)
    print(g,len(rows),flush=True)
    return rows


def report():
    data = read(RESULT/'binary_trials.csv.gz')
    cuts = read(RESULT/'paired_cuts.csv')
    rows = []
    for kind,*_ in BANDS:
        for level in LEVELS:
            group = [t for t in data if t['kind']==kind and int(t['snr'])==level]
            out = dict(kind=kind,snr=level,n=len(group))
            for a in cuts:
                key = a['shapes']
                cut = float(a['cut'])
                out['pass'+key] = sum(float(t['score'+key])>cut for t in group)
                out['pre'+key] = sum(float(t['pre'+key])>cut for t in group)
            print(out)
            rows.append(out)
    save(RESULT/'binary.csv',rows)


if __name__=='__main__':
    if '--run' in sys.argv:
        with ProcessPoolExecutor(2) as pool:
            save(RESULT/'binary_trials.csv.gz',[a for group in pool.map(worker,PROBE) for a in group])
    if '--run' not in sys.argv or (RESULT/'paired_cuts.csv').exists():
        report()
