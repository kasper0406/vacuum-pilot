"""Post hoc noise check of the file containing the loudest real peak. No changes to cuts."""
from survey import r,d,OUT,save,read,masks
import numpy as np


def investigate():
    g = int(read(OUT/'unshifted.csv')[0]['file'])
    x,blocks,_ = masks(g)
    rows = [a for a in read(OUT/'noise.csv.gz') if int(a['file'])==g]
    output = []
    for block,ws in blocks.items():
        local = d.weights(x[:,block*d.FS:(block+64)*d.FS],np.ones(64,bool))
        pooled = r.pool(ws)
        sel = [t for t in rows if int(t['block'])==block]
        q = [float(t['score']) for t in sel if int(t['shift'])==0]
        bg = [float(t['score']) for t in sel if int(t['shift'])]
        info = dict(gps=g+block,block=block,real=len(q),shifted=len(bg),
                    max_real=max(q,default=''),max_shifted=max(bg,default=''))
        for j,site in enumerate(r.IFOS):
            for lo,hi in [(32,400),(32,100),(100,200),(200,400)]:
                band = d.BAND&(d.F>=lo)&(d.F<hi)
                ratio = pooled[j,band]/local[j,band]
                info[f'{site}_{lo}_{hi}'] = np.median(ratio)
        output.append(info)
    save(OUT/'cluster.csv',output)
    for group in [output[:4],output[4:]]:
        print(len(group),sum(a['real'] for a in group),sum(a['shifted'] for a in group))
        print({k:round(np.median([a[k] for a in group]),3) for k in group[0] if '_' in k and k[0] in 'HL'})


if __name__ == '__main__':
    investigate()
