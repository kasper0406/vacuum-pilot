"""Cross-check GWOSC release checksums and re-read local SHA256 digests."""
import hashlib
from pathlib import Path
import json
from select_data import HERE,CACHE,HASHES,MANIFEST


if __name__ == '__main__':
    source = CACHE.parent/'strain-hdf.txt'
    published = {Path(path).name:md5 for md5,path in
                 (line.split() for line in source.read_text().splitlines() if line.strip())}
    hashes = json.loads(HASHES.read_text())
    assert len(hashes)==2*len(json.loads(MANIFEST.read_text()))==48
    for name,digest in hashes.items():
        path = CACHE/name
        with path.open('rb') as f:
            if hashlib.file_digest(f,'md5').hexdigest()!=published[name]:
                raise ValueError(f'GWOSC mismatch for {name}')
        with path.open('rb') as f:
            if hashlib.file_digest(f,'sha256').hexdigest()!=digest:
                raise ValueError(f'Local hash mismatch for {name}')
    print(f'{len(hashes)} GWOSC and local file digests verified')
