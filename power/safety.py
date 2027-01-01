"""Secondary diagnostics. Count distinct labeled parents and check the same tiles without injections."""
from report import *


def rows(tag,table):
    with (OUT/f'{tag}_{table}.csv').open() as f:return list(csv.DictReader(f))


def analyze(tag):
    bg=load(tag,'noise');gt=load(tag,'glitch_trials')
    y=load(tag,'trials')
    labels,_=label_data(bg,tag)
    zero={int(t):j for j,t in enumerate(bg['gps']) if bg['shift'][j]==0}
    p=[]
    for site,stamps in zip(IFOS,[bg['gps'],bg['gps']+bg['shift']]):
        chosen={}
        for r in sorted(labels,key=lambda q:float(q['snr'])):
            if r['ifo']==site and int(r['tile']) in zero:
                chosen[int(r['tile'])]=r['ml_label']
        ix=np.flatnonzero((bg['shift']!=0)&np.isin(stamps,list(chosen)))
        for t in np.unique(stamps[ix]):
            p.append((site,int(t),chosen[int(t)],ix[stamps[ix]==t]))
    pr=[];checks=[];local=[];morph=[];sub=[];decisions=[]
    rates=rows(tag,'rates')
    for mode in dict.fromkeys(r['mode'] for r in rates):
        cut={r['method']:float(r['floor']) for r in rates if r['mode']==mode and r['scope']=='slides'}
        for site,t,label,ix in p:
            pr.append(dict(mode=mode,site=site,second=t,label=label,n=len(ix),
                           **{m:(bg[m][ix]>cut[m]).sum() for m in METHODS}))
        for label in ['all']+sorted({r['ml_label'] for r in labels}):
            ix=np.array([zero[t] for t in sorted({int(r['tile']) for r in labels if
                       int(r['tile']) in zero and (label=='all' or r['ml_label']==label)})],int)
            if not len(ix):continue
            pp=[r for r in pr if r['mode']==mode and (label=='all' or r['label']==label)]
            for m in METHODS:
                morph.append(dict(mode=mode,method=m,label=label,seconds=len(ix),
                          zero=(bg[m][ix]>cut[m]).sum(),parents=len(pp),ever=sum(r[m]>0 for r in pp)))
        # Require that neither comparison fired in either uninjected tile.
        for k in KINDS[:3]:
            a=np.flatnonzero((gt['kind']==k)&(gt['glitch_tile']==1));b=a+3
            np.testing.assert_array_equal(gt['label_second'][b],gt['label_second'][a])
            assert (gt['glitch_tile'][b]==0).all()
            ok=np.ones(len(a),bool)
            for i in (a,b):
                j=[zero[int(t)] for t in gt['gps'][i]]
                for m in ('previous','combined'):ok&=bg[m][j]<=cut[m]
            for mask,sel in [('all',np.ones(len(a),bool)),('quiet_before_injection',ok)]:
                for snr in (0,8,12,20):
                    q=sel&((gt['snr'][a]==snr) if snr else True)
                    for m in ('previous','wide','weighted','glitch','ambiguity','combined','win_only'):
                        on=gt[m][a[q]]>cut[m]
                        ref=gt[m][b[q]]>cut[m]
                        local.append(dict(mode=mode,kind=k,snr=snr,subset=mask,method=m,n=q.sum(),
                            on=on.sum(),control=ref.sum(),lost=(ref&~on).sum(),gained=(on&~ref).sum()))
            # Nominal injection characteristics where outcomes disagree.
            flag=y['kind']==k
            a=y['previous']>cut['previous'];b=y['combined']>cut['combined']
            for i in np.flatnonzero(flag&(a!=b)):
                decisions.append(dict(mode=mode,kind=k,gps=int(y['gps'][i]),snr=y['snr'][i],
                    outcome='lost' if a[i] else 'gained',**{u:y[u][i] for u in
                         ('ratio','a','p','profile','previous','combined','A','lognet','R','near','chi_H','chi_L')}))
        for kind in KINDS:
            for g in np.unique(y['file']):
                ix=(y['kind']==kind)&(y['file']!=g)
                sub.append(dict(mode=mode,kind=kind,omit=int(g),n=ix.sum(),**{m:(y[m][ix]>cut[m]).sum() for m in METHODS}))
    for key,v in [('parents',pr),('control_check',local),('morphology',morph),('omit',sub),('discordant',decisions)]:
        write(OUT/f'{tag}_{key}.csv',v)


if __name__=='__main__':
    for tag in sys.argv[1:] or TAGS:analyze(tag)
