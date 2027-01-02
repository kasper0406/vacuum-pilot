"""Download checksum-verified public GWOSC pairs with a bounded lookahead."""
from concurrent.futures import ThreadPoolExecutor
import subprocess
import sys
import time
from sample import RAW,CACHE,manifest,inputs,filename,SITES


def get(g,site,md5):
    name = filename(g,site)
    file = RAW/name
    if file.exists() and inputs.digest(file,'md5')==md5:
        return
    directory = g//1048576*1048576
    mirror = ('https://osdf-director.osg-htc.org/api/v1.0/director/object/'
              f'gwdata/O3b/strain.4k/hdf.v1/{site}/{directory}/{name}')
    archive = f'https://gwosc.org/archive/data/O3b_4KHZ_R1/{directory}/{name}'
    temp = file.with_suffix('.hdf5.part')
    for attempt in range(20):
        if temp.exists() and inputs.digest(temp,'md5')==md5:
            temp.replace(file)
            print('verified',name,flush=True)
            return
        url = archive if attempt%4==3 else mirror
        proc = subprocess.run(['curl','-fsSL','--continue-at','-','--connect-timeout','45',
                               '--speed-time','120','--speed-limit','4096','--max-time','3600',
                               '-o',temp,url])
        if proc.returncode==0 and inputs.digest(temp,'md5')==md5:
            temp.replace(file)
            print('verified',name,flush=True)
            return
        # A completed but invalid file cannot be repaired by appending bytes.
        if proc.returncode in (0,33) and temp.exists():
            temp.unlink()
        time.sleep(min(20*(attempt+1),180))
    raise RuntimeError(name)


def fetch(stage):
    RAW.mkdir(exist_ok=True,parents=True)
    records = manifest()[stage]
    digests = inputs.official()
    remaining = [g for g,_ in records if not (CACHE/'done'/f'{g}.json').exists()]
    remaining.sort(key=lambda g:not any((RAW/filename(g,k)).exists() for k in SITES))
    active = {}
    with ThreadPoolExecutor(4) as pool:
        while remaining or active:
            for k in list(active):
                if active[k].done():
                    active.pop(k).result()
            used = set(g for g,k in active)
            used.update(int(p.name.split('-')[-2]) for p in RAW.glob('*.hdf5'))
            while remaining and len(active)<=6 and len(used)<24:
                g = remaining.pop(0)
                used.add(g)
                for site in SITES:
                    active[g,site] = pool.submit(get,g,site,digests[filename(g,site)])
            if active or remaining:
                time.sleep(2)


if __name__=='__main__':
    fetch(sys.argv[1])
