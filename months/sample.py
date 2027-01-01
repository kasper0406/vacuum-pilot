"""Fresh O3b sample based solely on public quality masks and release manifests."""
import json
import random
import sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
BROAD = HERE.parent/'broad'
sys.path.insert(0,str(BROAD))
import inputs
from inputs import SITES, START, END, filename

CACHE = HERE.parent/'.inputs'/'months'
RAW = CACHE/'files'
RESULT = HERE/'results'
MANIFEST = HERE/'sample.json'


def excluded():
    dates = set()
    for tag in ('strain','follow_strain','replication_strain'):
        dates.update(int(key.split('-')[-2]) for key in json.loads((BROAD/(tag+'.json')).read_text()))
    return dates


def generate():
    for k,h in json.loads((BROAD/'metadata.json').read_text()).items():
        if inputs.digest(inputs.DATA/k)!=h:
            raise ValueError(k)
    mask = inputs.clean_mask()
    old = excluded()
    published = inputs.official()
    groups = [[] for _ in range(6)]
    for g in range((START//4096+1)*4096,END-4095,4096):
        if g in old or not all(filename(g,k) in published for k in SITES):
            continue
        n = int(mask[g-START:g-START+4096].reshape(-1,64).all(1).sum())
        if n>=44:
            groups[6*(g-START)//(END-START)].append([g,n])
    rng = random.Random(390202719)
    for group in groups:
        rng.shuffle(group)
    val = [t for group in groups for t in group[:6]]
    main = [t for group in groups for t in group[6:]]
    rng.shuffle(main)
    return dict(validation=val,survey=main)


def manifest():
    return json.loads(MANIFEST.read_text())


if __name__=='__main__':
    data = generate()
    inputs.store(MANIFEST,data)
    for k,rows in data.items():
        print(k,len(rows),'pairs',sum(n for _,n in rows)/1440,'potential days')
