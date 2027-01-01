"""Confirm the prespecified soft score in newly downloaded files."""
from soft import calibrate
from extra_pairs import EXTRA
import experiment as run
from experiment import *
CONF=OUT/'confirmation.json'


def frozen():
    cfg=json.loads(LOCK.read_text())
    assert cfg['source']==source() and cfg['cal']==digest(OUT/'cal_noise.csv.gz')
    names=['soft.py','extra_pairs.py','confirm_soft.py','CONFIRM.md','report.py','results/lock.json']
    return {f:digest(ROOT/f) for f in names}


def worker(gps):
    # Limit injection label selection to the new sample. The search ignores labels.
    run.FILES=tuple(EXTRA)
    for site,size in zip(IFOS,EXTRA[gps]):
        path=DATA/filename(gps,site)
        for _ in range(600):
            if path.exists():break
            time.sleep(2)
        assert path.stat().st_size==size
    return process(gps)


def main():
    if CONF.exists():raise FileExistsError('Archive prior confirmation first')
    cfg=dict(floors=calibrate(),source=frozen())
    CONF.write_text(json.dumps(cfg,indent=2)+'\n')
    print('Confirmation locked',cfg['floors']['soft'],flush=True)
    tables={k:[] for k in TABLES}
    with ProcessPoolExecutor(2) as pool:
        for record in pool.map(worker,EXTRA):
            for k in TABLES:tables[k].extend(record[k])
    assert cfg['source']==frozen()
    for _ in range(60):
        if (ROOT/'extra.json').exists():break
        time.sleep(2)
    for f,h in json.loads((ROOT/'extra.json').read_text()).items():
        assert digest(DATA/f)==h
    run.FILES=tuple(EXTRA)
    write(ROOT/'extra_labels.csv',getlabels())
    for k,v in tables.items():
        if v:write(OUT/f'extra_{k}.csv.gz',v)


if __name__=='__main__':main()
