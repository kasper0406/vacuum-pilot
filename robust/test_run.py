"""Equivalent to study.py test with independent files processed two at a time."""
from concurrent.futures import ProcessPoolExecutor
from study import *


def worker(gps):
    return process(gps,'test',bank(),profiles())


def run():
    lock=json.loads(LOCK.read_text())
    assert lock['source']==source() and lock['cal_hash']==digest(OUT/'cal_noise.csv.gz')
    verify('test',FRESH)
    total={}
    with ProcessPoolExecutor(2) as pool:
        for record in pool.map(worker,FRESH):
            for k,rows in record.items():
                total.setdefault(k,[]).extend(rows)
    for k,v in total.items():
        write(OUT/('test_'+k+'.csv'+('.gz' if k in ('noise','trials') else '')),v)


if __name__=='__main__':
    run()
