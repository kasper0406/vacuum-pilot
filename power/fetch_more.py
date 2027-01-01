"""Fresh O3a pairs selected by catalog metadata or external glitch density."""
import sys,json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
ROOT=Path(__file__).resolve().parent
OUT=ROOT/'results'
OUT.mkdir(exist_ok=True)
sys.path.insert(0,str(ROOT.parent/'robust'))
import data as old
from data import DATA,IFOS,CAL,filename,digest,obtain

MERGERS={
  1239166976:(129481522,129762574),
  1240338432:(129614992,129985626),
  1241812992:(128811824,129755806),
  1242980352:(129657347,129879544),
  1247604736:(129189889,129969670),
  1252753408:(129462089,129852049)}
RICH={
  1238351872:(129504669,123679420),
  1240768512:(123378609,130026724),
  1243344896:(129695377,126539217),
  1243623424:(120356819,130171963),
  1248759808:(129879102,130002111),
  1253621760:(129618212,129831994)}
TARGET=(1249071104,1246486528)
FILES=tuple(MERGERS)+tuple(RICH)
assert len(set(FILES))==len(FILES)
assert not set(FILES).intersection(set(old.FRESH)|set(old.SEEN)|set(old.TEST)|set(old.CAL)|set(old.PREVIOUS))


def download(table,tag):
    DATA.mkdir(parents=True,exist_ok=True)
    with ThreadPoolExecutor(4) as pool:
        hashes=dict(pool.map(obtain,[(g,d,n) for g,s in table.items() for d,n in zip(IFOS,s)]))
    manifest=ROOT/(tag+'.json')
    if manifest.exists():
        if hashes!=json.loads(manifest.read_text()):
            raise ValueError('Strain file digest mismatch')
    else:
        manifest.write_text(json.dumps(hashes,indent=2)+'\n')


if __name__=='__main__':
    for tag in sys.argv[1:] or ['mergers','rich']:
        download({'mergers':MERGERS,'rich':RICH}[tag],tag)
