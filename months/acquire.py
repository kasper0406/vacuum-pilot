"""Download checksum-verified public GWOSC pairs with a bounded lookahead."""
from concurrent.futures import ThreadPoolExecutor
from itertools import chain
import subprocess
import sys
import time
from sample import RAW,CACHE,manifest,inputs,filename,SITES


def get(g,site,md5):
    name = filename(g,site)
    file = RAW/name
    if file.exists() and inputs.digest(file,'md5')==md5:
        return
    url = f'https://gwosc.org/archive/data/O3b_4KHZ_R1/{g//1048576*1048576}/{name}'
    temp = file.with_suffix('.hdf5.part')
    for attempt in range(5):
        if subprocess.run(['curl','-fsSL','--retry','4','--retry-delay','15','--max-time','900',
                           '-o',temp,url]).returncode==0 and inputs.digest(temp,'md5')==md5:
            temp.replace(file)
            print('verified',name,flush=True)
            return
        time.sleep(20*(attempt+1))
    raise RuntimeError(name)


def fetch(stage):
    RAW.mkdir(exist_ok=True,parents=True)
    records = manifest()[stage]
    digests = inputs.official()
    remaining = [g for g,_ in records if not (CACHE/'done'/f'{g}.json').exists()]
    active = {}
    with ThreadPoolExecutor(8) as pool:
        while remaining or active:
            for k in list(active):
                if active[k].done():
                    active.pop(k).result()
            used = set(g for g,k in active)
            used.update(int(p.name.split('-')[-2]) for p in RAW.glob('*.hdf5'))
            while remaining and len(active)<=12 and len(used)<44:
                g = remaining.pop(0)
                used.add(g)
                for site in SITES:
                    active[g,site] = pool.submit(get,g,site,digests[filename(g,site)])
            if active or remaining:
                time.sleep(2)


if __name__=='__main__':
    fetch(sys.argv[1])
