"""Get only the three catalog/label inputs, using the existing archived digests."""
import json
from select_data import HERE,CACHE
import sys
sys.path.insert(0,str(HERE.parent/'followup'))
from fetch import download,urls


if __name__ == '__main__':
    CACHE.mkdir(exist_ok=True,parents=True)
    expected = json.loads((HERE.parent/'followup/inputs.json').read_text())
    for item in urls():
        if item[0].endswith(('csv','json')):
            name,digest = download(item)
            if expected[name]!=digest:
                raise ValueError(f'Changed data for {name}')
