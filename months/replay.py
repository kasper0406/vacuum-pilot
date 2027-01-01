"""Integration check on a previously analyzed O3b pair, outside the survey."""
from sample import inputs,BROAD,excluded
import engine
from forward import read,r
from stream import verify
from summarize_survey import secondary
import numpy as np


def main():
    g = 1258373120
    assert g in excluded()
    engine.RAW = inputs.DATA
    result = engine.evaluate(g,'survey')
    verify(result,'survey',g)
    def key(a):
        return int(a['second']),int(a['shift'])
    old = {key(t):t for t in read(BROAD/'results/long_scan.csv.gz') if int(t['file'])==g}
    new = {key(t):t for t in result['passing']}
    assert new.keys()==old.keys()
    for k in old:
        np.testing.assert_allclose([float(old[k][v]) for v in ('score',*r.FIELDS)],
                                   [float(new[k][v]) for v in ('score',*r.FIELDS)],rtol=.00002)
    winner = new[1258374927,0]
    assert secondary(winner)
    expected = read(BROAD/'results/long_peaks.csv')[0]
    np.testing.assert_allclose([winner[k] for k in ('forward','reverse')],
                               [float(expected[k]) for k in ('forward','reverse')],rtol=.00002)
    print(g,len(old),'matched records, 46 alignments and the direction control verified')


if __name__=='__main__':
    main()
