"""Fresh confirmation set. First metadata-qualified draw from each of six intervals."""
from fetch_more import download,FILES,old
EXTRA={
  1238327296:(129463373,125516806),
  1242771456:(125065448,129815299),
  1245450240:(129361667,122843439),
  1247678464:(129208125,129993286),
  1249615872:(129622486,129883078),
  1252950016:(129488756,129843547)}
assert not set(EXTRA).intersection(set(FILES)|set(old.FRESH)|set(old.SEEN)|set(old.TEST)|set(old.CAL)|set(old.PREVIOUS))
if __name__=='__main__':download(EXTRA,'extra')
