"""Public inputs for the independent O3a study. Run with Python 3 and curl."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib
import json
import subprocess

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / ".inputs" / "independent"
CAL = [1240944640, 1241718784, 1242456064]
TEST = [1246486528, 1251008512, 1252626432]
CATALOG = "https://gwosc.org/eventapi/json/GWTC-2.1-confident/"
SPY = "https://zenodo.org/records/5649212/files/"
IFOS = ("H1", "L1")


def urls():
    yield "events.json", CATALOG
    for d in IFOS:
        yield f"{d}_O3a.csv", SPY + f"{d}_O3a.csv?download=1"
        for s in CAL + TEST:
            name = f"{d[0]}-{d}_GWOSC_O3a_4KHZ_R1-{s}-4096.hdf5"
            yield name, f"https://gwosc.org/archive/data/O3a_4KHZ_R1/{s//1048576*1048576}/{name}"


# Public file sizes from /api/v2/strain-files/{ifo}-{gps}-4kHz.
# H1 and L1 have 14% and 62% duty near GW190814, hence smaller compressed files.
LENGTHS = {
    (1248239616, "H1"): 129629383, (1248239616, "L1"): 129975241,
    (1249849344, "H1"): 19023773, (1249849344, "L1"): 80878977,
    (1253752832, "H1"): 129547081, (1253752832, "L1"): 129853961,
}


def download(item):
    name, url = item
    path = DATA / name
    if not path.exists():
        temp = path.with_suffix(".partial")
        expected = LENGTHS.get((int(name.split("-")[-2]),name[2:4])) if path.suffix==".hdf5" else None
        if not (expected and temp.exists() and temp.stat().st_size == expected):
            subprocess.run(["curl", "-fLsS", "--max-time", "1200", "--retry", "3",
                            "-o", temp, url], check=True)
        if expected and temp.stat().st_size != expected:
            raise ValueError(f"{name} size mismatch")
        if not expected and path.suffix == ".hdf5" and temp.stat().st_size < 100_000_000:
            raise ValueError(f"{name} truncated")
        temp.replace(path)
    with path.open("rb") as f:
        digest = hashlib.file_digest(f, "sha256").hexdigest()
    print(name, digest, flush=True)
    return name, digest


if __name__ == "__main__":
    DATA.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(3) as pool:
        hashes = dict(pool.map(download, urls()))
    manifest = HERE / "inputs.json"
    if manifest.exists():
        if hashes != json.loads(manifest.read_text()):
            raise ValueError("Input hashes differ from the study")
    else:
        manifest.write_text(json.dumps(hashes, indent=2)+"\n")
