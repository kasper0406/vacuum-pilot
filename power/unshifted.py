"""Exploratory equal-count check on coincident noise itself, with no slide selection."""
from validation import *


def audit():
    out=[]
    for tag in (*TAGS,'extra'):
        bg=add(load(tag,'noise'));y=add(load(tag,'trials'));gt=add(load(tag,'glitch_trials'))
        gl=labels(tag,bg)[1];z=bg['shift']==0
        for m in CHECK:
            cut=threshold(bg[m][z]);hit=bg[m]>cut
            assert (hit&z).sum()==z.sum()//600
            out.append(dict(sample=tag,method=m,floor=cut,seconds=z.sum(),accepted=(hit&z).sum(),
                 rate=(hit&z).sum()*3600/z.sum(),glitch_seconds=(z&gl).sum(),glitch_hits=(hit&z&gl).sum(),
                 **{k:((y['kind']==k)&(y[m]>cut)).sum() for k in KINDS},
                 **{'overlap_'+k:((gt['kind']==k)&(gt['glitch_tile']==1)&(gt[m]>cut)).sum() for k in KINDS[:3]}))
    write(OUT/'unshifted.csv',out)


if __name__=='__main__':audit()
