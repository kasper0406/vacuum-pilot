"""New GWOSC O3a H1/L1 file pairs, selected using metadata only."""
import hashlib
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import sys

HERE=Path(__file__).resolve().parent
OLD=HERE.parent/'expanded'
OUT=HERE/'results'
OUT.mkdir(exist_ok=True)
sys.path.insert(0,str(OLD))
from fresh import DATA, IFOS, CAL, TEST, PREVIOUS, FRESH as SEEN
SIZES={
    1239195648:(129481471,129751041),
    1246048256:(129405253,129888606),
    1248616448:(129504252,129977163),
    1248833536:(129934580,129982792),
    1249071104:(129859125,130000784),
    1252696064:(129608594,129809296)}
FRESH=tuple(SIZES)
assert set(FRESH).isdisjoint(set(CAL+TEST)|set(PREVIOUS)|set(SEEN))


def digest(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()


def filename(g,d):
    return f'{d[0]}-{d}_GWOSC_O3a_4KHZ_R1-{g}-4096.hdf5'


def obtain(pair):
    gps,site,size=pair
    name=filename(gps,site)
    path=DATA/name
    if not path.exists():
        url=f'https://gwosc.org/archive/data/O3a_4KHZ_R1/{gps//1048576*1048576}/{name}'
        tmp=path.with_suffix('.part')
        subprocess.run(['curl','-fsSL','--max-time','1200','--retry','10','--retry-delay','25',
                        '-o',tmp,url],check=True)
        if tmp.stat().st_size!=size:
            raise ValueError(f'Bad size for {name}')
        tmp.replace(path)
    if path.stat().st_size!=size:
        raise ValueError(name)
    h=digest(path)
    print(name,h,flush=True)
    return name,h


if __name__=='__main__':
    DATA.mkdir(parents=True,exist_ok=True)
    with ThreadPoolExecutor(4) as pool:
        hashes=dict(pool.map(obtain,[(g,d,n) for g in FRESH for d,n in zip(IFOS,SIZES[g])]))
    manifest=HERE/'inputs.json'
    if manifest.exists():
        if hashes!=json.loads(manifest.read_text()):
            raise ValueError('Strain file digest mismatch')
    else:
        manifest.write_text(json.dumps(hashes,indent=2)+'\n')
