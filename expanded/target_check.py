"""Secondary robustness checks on the same known event. No parameter tuning."""
import json
from scoring import d,np,LOCK,templates,values,full,rank,write


def run():
    gps=d.TEST[0]
    epoch=d.events()['GW190706_222641']
    x,good=d.load(gps)
    sec=int(epoch)-gps
    clean=good.copy()
    clean[sec-8:sec+9]=False
    block=sec//64*64
    other=block^64
    bank=templates()
    out=[]
    floors=json.loads(LOCK.read_text())['floors']
    native=block+4*((sec-block-2)//4)
    tile=sec-native
    assert 2<=tile<=5
    start=round((epoch-gps-3.5)*d.FS)
    assert good[native:native+8].all()
    # Shift the full tapered buffer by an integer number of seconds.
    y=np.stack([d.windows(x[:,start:start+d.N]),
                d.windows(x[:,native*d.FS:native*d.FS+d.N])*np.exp(2j*np.pi*d.F*(tile-3))])
    for offset in range(-4,5):
        if not offset: continue
        i=block+64*offset
        w=d.weights(x[:,i*d.FS:(i+64)*d.FS],clean[i:i+64])
        if w is None:continue
        for kind,scores in zip(('centered','grid'),full(y,w,bank)):
            r=values(scores)
            out.append(dict(kind=kind,offset=offset,nominal=int(i==other),**r,
                       **{m+'_pass':int(v>floors[m]) for m,v in rank(r).items()}))
    write("target_check.csv",out)


if __name__=="__main__":
    run()
