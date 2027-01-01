"""Frozen new O3a file list. Sizes from the GWOSC v2 strain file metadata."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib
import json
import sys
import subprocess

HERE=Path(__file__).resolve().parent
OLD=HERE.parent/'followup'
sys.path.insert(0,str(OLD))
from fetch import DATA, IFOS, CAL, TEST
from confirm import FILES as PREVIOUS

SIZES={
    1242312704:(129679303,114033381),
    1242439680:(129564178,129849154),
    1243533312:(129596712,94199080),
    1246523392:(129338185,130158263),
    1248329728:(129547409,129983289),
    1253322752:(129543119,129860847)}
FRESH=tuple(SIZES)
assert not set(FRESH).intersection(CAL+TEST+list(PREVIOUS))


def download(item):
    gps,ifo,length=item
    name=f"{ifo[0]}-{ifo}_GWOSC_O3a_4KHZ_R1-{gps}-4096.hdf5"
    path=DATA/name
    if not path.exists():
        url=f"https://gwosc.org/archive/data/O3a_4KHZ_R1/{gps//1048576*1048576}/{name}"
        tmp=path.with_suffix(".part")
        subprocess.run(["curl","-fsSL","--max-time","1500","--retry","8","--retry-delay","20","-o",tmp,url],check=True)
        if tmp.stat().st_size!=length:
            raise ValueError(f"{name} size mismatch")
        tmp.replace(path)
    if path.stat().st_size!=length:
        raise ValueError(name)
    with path.open('rb') as f:
        h=hashlib.file_digest(f,'sha256').hexdigest()
    print(name,h,flush=True)
    return name,h


if __name__=="__main__":
    DATA.mkdir(parents=True,exist_ok=True)
    with ThreadPoolExecutor(3) as pool:
        hashes=dict(pool.map(download,[(g,d,n) for g in FRESH for d,n in zip(IFOS,SIZES[g])]))
    target=HERE/"inputs.json"
    if target.exists():
        if hashes!=json.loads(target.read_text()):
            raise ValueError("Independent study input digest mismatch")
    else:
        target.write_text(json.dumps(hashes,indent=2)+"\n")
