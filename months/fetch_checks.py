"""Public data for descriptive follow-up of the fixed >25 sample."""
import csv
from concurrent.futures import ThreadPoolExecutor
from sample import CACHE,RESULT,filename,inputs
from acquire import get


def plan():
    md5 = inputs.official()
    jobs = set()
    with (RESULT/'real.csv').open() as f:
        for t in csv.DictReader(f):
            if float(t['score'])<=25:
                continue
            g,i = int(t['file']),int(t['block'])
            if filename(g,'V1') in md5:
                jobs.add((g,'V1'))
            if not (CACHE/'snapshots'/f'{g}-{i}.npz').exists():
                jobs.update((g,site) for site in ('H1','L1'))
    return [(g,site,md5[filename(g,site)]) for g,site in sorted(jobs)]


if __name__=='__main__':
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(lambda job:get(*job),plan()))
