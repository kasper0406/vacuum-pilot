"""Public O3b metadata, independent sample and verified R1 bulk downloads."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib
import json
import random
import subprocess
import sys
import time
import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE.parent/'.inputs'/'o3b'
RESULT = HERE/'results'
START,END = 1256655618,1269363618
SITES = ('H1','L1')
FLAGS = ('DATA','CBC_CAT1','CBC_CAT2','BURST_CAT1','BURST_CAT2',
         'NO_CBC_HW_INJ','NO_BURST_HW_INJ','NO_DETCHAR_HW_INJ','NO_STOCH_HW_INJ')
URL = 'https://gwosc.org/'
META = {'strain-hdf.txt': URL+'archive/md5/O3b_4KHZ_R1/strain-hdf.txt',
        'gwtc3.json':URL+'eventapi/json/GWTC-3-confident/',
        'marginal.json':URL+'eventapi/json/GWTC-3-marginal/'}
for site in SITES:
    for flag in FLAGS:
        tag = f'{site}_{flag}'
        META[tag+'.json'] = f'{URL}timeline/segments/json/O3b_4KHZ_R1/{tag}/{START}/{END-START}/'
LABELS = {'H1_O3b.csv':'590290fe3c7ddf8cd9fa85c3a09cd5e4','L1_O3b.csv':'90d0bc16448bca72818ed9abf267979c'}


def digest(path,method='sha256'):
    with path.open('rb') as f:
        return hashlib.file_digest(f,method).hexdigest()


def get(name,url,md5=None):
    f = DATA/name
    if not f.exists():
        part = f.with_suffix(f.suffix+'.partial')
        subprocess.run(['curl','-fsSL','--retry','5','--retry-delay','10','--max-time','900',
                        '-o',part,url],check=True)
        if md5 and digest(part,'md5')!=md5:
            raise ValueError(f'Bad checksum {name}')
        if name.endswith('.json'):
            json.loads(part.read_bytes())
        part.replace(f)
    if md5 and digest(f,'md5')!=md5:
        raise ValueError(f'Mismatch {name}')
    print(name,flush=True)
    return name,digest(f)


def store(path,value):
    if path.exists():
        if json.loads(path.read_text())!=value:
            raise ValueError(f'{path} changed')
    else:
        path.write_text(json.dumps(value,indent=2)+'\n')


def mask():
    valid = np.ones(END-START,bool)
    for site in SITES:
        for flag in FLAGS:
            name = site+'_'+flag
            table = json.loads((DATA/(name+'.json')).read_bytes())
            assert (table['start'],table['end'],table['id'])==(START,END,name)
            ok = np.zeros_like(valid)
            for a,b in table['segments']:
                ok[max(a-START,0):b-START] = True
            valid &= ok
    return valid


def catalog():
    return {entry['commonName']:entry['GPS'] for name in ['gwtc3.json','marginal.json']
            for entry in json.loads((DATA/name).read_bytes())['events'].values()}


def clean_mask():
    m = mask()
    for gps in catalog().values():
        j = int(gps)-START
        if -16<=j<len(m)+16:
            m[max(j-16,0):j+17] = False
    return m


def official():
    return {Path(k).name:h for h,k in (line.split() for line in (DATA/'strain-hdf.txt').read_text().splitlines() if line.strip())}


def filename(g,site):
    return f'{site[0]}-{site}_GWOSC_O3b_4KHZ_R1-{g}-4096.hdf5'


def choose():
    m = clean_mask()
    files = official()
    valid = []
    for g in range((START//4096+1)*4096,END-4095,4096):
        window = m[g-START:g-START+4096]
        if window.reshape(-1,64).all(1).sum()>=57 and all(filename(g,d) in files for d in SITES):
            valid.append(g)
    starts = np.linspace(START,END,7)
    seed = random.Random(390202710)
    picked = []
    for a,b in zip(starts,starts[1:]):
        options = [g for g in valid if a<=g<b]
        print('eligible',int(a),len(options))
        picked.extend(seed.sample(options,8))
    store(HERE/'sample.json',picked)
    print('sample',len(picked),'live s',sum(m[g-START:g-START+4096].reshape(-1,64).all(1).sum()*60 for g in picked))


def strain(gps,tag,workers=8):
    files = official()
    def fetch(args):
        g,site = args
        name = filename(g,site)
        return get(name,f'{URL}archive/data/O3b_4KHZ_R1/{g//1048576*1048576}/{name}',files[name])
    with ThreadPoolExecutor(workers) as pool:
        out = dict(pool.map(fetch,[(g,s) for g in gps for s in SITES]))
    store(HERE/(tag+'.json'),out)


if __name__=='__main__':
    DATA.mkdir(exist_ok=True,parents=True)
    if '--metadata' in sys.argv:
        with ThreadPoolExecutor(4) as pool:
            hashes = dict(pool.map(lambda name:get(name,META[name]),META))
        store(HERE/'metadata.json',hashes)
    if '--labels' in sys.argv:
        store(HERE/'labels.json',dict(get(n,'https://zenodo.org/records/5649212/files/'+n+'?download=1',md5)
                                      for n,md5 in LABELS.items()))
    if '--select' in sys.argv:
        choose()
    if '--strain' in sys.argv:
        strain(json.loads((HERE/'sample.json').read_text()),'strain')
