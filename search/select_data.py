"""Reproducible sample from metadata only. Never read strain to select dates."""
import json
import random
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import sys
HERE = Path(__file__).resolve().parent
CACHE = HERE.parent / '.inputs' / 'independent'
MANIFEST = HERE / 'selection.json'
HASHES = HERE / 'strain.json'
EXCLUDED = set(json.loads((HERE / 'excluded.json').read_text()))
COUNT = 24


def metadata(gps):
    sizes = []
    for det in ('H1', 'L1'):
        f = CACHE / f'{det}-{gps}.json'
        if not f.exists():
            url = f'https://gwosc.org/api/v2/strain-files/{det}-{gps}-4kHz?format=json'
            for attempt in range(4):
                result = subprocess.check_output(['curl','-sSL','--retry','4','--max-time','60',
                                                  '-w','%{http_code}',url])
                if result[-3:] == b'404':
                    return None
                if result[-3:] == b'200' and result.startswith(b'{'):
                    data = result[:-3]
                    json.loads(data)
                    break
            else:
                raise ValueError(f'No JSON for {url}')
            f.write_bytes(data)
        meta = json.loads(f.read_bytes())
        assert (meta['gps_start'], meta['detector']) == (gps, det)
        bits = {r['bit']:r['sum'] for r in meta['bitsums']}
        if any(bits.get(k,0) < 4000 for k in (0,1,2,4,5,32,33,34,36)):
            return None
        sizes.append(meta['filesize_bytes'])
    return sizes


def select():
    starts = [g for g in range(1238166018//4096*4096 + 4096,1253977218-4095,4096)
              if g not in EXCLUDED]
    random.Random(390202701).shuffle(starts)
    pairs = {}
    with ThreadPoolExecutor(5) as pool:
        for i in range(0,len(starts),10):
            batch = starts[i:i+10]
            for g, sizes in zip(batch, pool.map(metadata,batch)):
                if sizes:
                    pairs[str(g)] = sizes
                    print('selected',len(pairs),g,flush=True)
                    if len(pairs) == COUNT:
                        return pairs
    raise RuntimeError('Insufficient eligible data')


def verify_or_write(path, data):
    if path.exists():
        if json.loads(path.read_text()) != data:
            raise ValueError(f'Changed data: {path}')
    else:
        path.write_text(json.dumps(data,indent=2)+'\n')


if __name__ == '__main__':
    CACHE.mkdir(parents=True,exist_ok=True)
    if '--select' in sys.argv:
        verify_or_write(MANIFEST,select())
    if '--fetch' in sys.argv:
        sys.path.insert(0,str(HERE.parent/'robust'))
        from data import obtain, IFOS
        items = [(int(g),d,n) for g,sz in json.loads(MANIFEST.read_text()).items()
                 for d,n in zip(IFOS,sz)]
        with ThreadPoolExecutor(5) as pool:
            verify_or_write(HASHES,dict(pool.map(obtain,items)))
