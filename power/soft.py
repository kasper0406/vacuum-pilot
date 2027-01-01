"""Exploratory rule developed on the main test. Validate it on a third sample."""
from report import *


def scores(x):
    z=np.stack([x[k] for k in FIELDS],axis=1)
    g,(solo,separate,residual,amb)=gates(z)
    flag=solo|separate|residual|amb
    binary_win=x['near']>x['lognet']
    return np.where(g['weighted']&~binary_win,x['R']*np.where(flag,.5,1.),-1.)


def add(x):
    x['soft']=scores(x)
    return x


def calibrate():
    cal=add(load('cal','noise'))
    f=json.loads(LOCK.read_text())['floors']
    return dict(f,soft=threshold(cal['soft'][cal['shift']!=0]))


if __name__=='__main__':
    f=calibrate()
    print('fixed',f['soft'])
    for k in ['target','mergers']:
        e=add(load(k,'events'))
        print(k,'event survivors',sum(e['soft']>f['soft']),e['soft'].max())
    bg=add(load('mergers','noise'));y=add(load('mergers','trials'));gt=add(load('mergers','glitch_trials'))
    cut=threshold(bg['soft'][bg['shift']!=0])
    print('matched',cut)
    for k in KINDS:print(k,((y['kind']==k)&(y['soft']>cut)).sum(),
                           ((gt['kind']==k)&(gt['glitch_tile']==1)&(gt['soft']>cut)).sum())
