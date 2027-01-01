"""Replay any lost uniform-epoch trials in their own tile and both neighbors."""
import csv
import json
from scoring import d,np,OUT,LOCK,templates,values,full,rank,write,injections,read


def run():
    rows=read('test_injections.csv.gz')
    floors=json.loads(LOCK.read_text())['floors']
    h=rank(rows)
    lost=(rows['kind']=='uniform')&(h['base']>floors['base'])&(h['guard']<=floors['guard'])
    output=[]
    for i in np.flatnonzero(lost):
        gps=int(rows['file'][i])
        block=int(rows['block'][i])-gps
        x,clean=d.load(gps)
        for t in d.events().values():
            if gps<=t<gps+4096:
                clean[max(0,int(t)-gps-8):int(t)-gps+9]=False
        other=block^64
        w=d.weights(x[:,other*d.FS:(other+64)*d.FS],clean[other:other+64])
        starts=block+np.arange(0,60,4)
        buf=d.windows(np.stack([x[:,t*d.FS:t*d.FS+d.N] for t in starts]))
        data,params=injections(buf,w,d.SEED+gps+block)
        j=np.flatnonzero(starts+gps+3==rows['gps'][i]).item()
        assert params[j]['uniform_epoch']==rows['uniform_epoch'][i]
        tile=data[3*len(starts)+j]
        offsets=np.arange(-1,2)
        shifted=tile[None]*np.exp(2j*np.pi*d.F*offsets[:,None,None])
        scores=full(shifted,w,templates())
        np.testing.assert_allclose(scores[1,0],rows['log'][i],rtol=1e-6)
        for o,r in zip(offsets,scores):
            v=values(r)
            output.append(dict(gps=rows['gps'][i],epoch=rows['uniform_epoch'][i],offset=o,**v,
                         **{m+'_pass':int(z>floors[m]) for m,z in rank(v).items()}))
    if output:
        write('edge.csv',output)


if __name__=='__main__':
    run()
