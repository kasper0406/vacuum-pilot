"""Generate figures from archived scores only."""
from pathlib import Path
import numpy as np
import csv,gzip
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

OUT=Path(__file__).parent/'results'
INK='#142d40'
STEEL='#536579'
TEAL='#02796b'
RUST='#b35026'
GRAY='#d8e1e6'
COLORS=[STEEL,RUST,TEAL]
SEARCH=('previous','combined','soft')
NAMES=('Previous bank','Hard veto','Soft veto')
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,
    'axes.spines.left':False,'axes.edgecolor':GRAY,'axes.labelcolor':STEEL,
    'text.color':INK,'xtick.color':STEEL,'ytick.color':STEEL,
    'font.family':'DejaVu Sans','axes.titleweight':'bold','axes.titlecolor':INK,
    'xtick.major.size':0,'ytick.major.size':0,'pdf.fonttype':42})


def rows(tag,k):
    with (OUT/f'validation_{tag}_{k}.csv').open() as f:return list(csv.DictReader(f))


def save(f,name):
    f.savefig(OUT/(name+'.png'),dpi=160)
    f.savefig(OUT/(name+'.pdf'))
    plt.close(f)


def heading(f,title,note):
    f.text(.045,.925,title,size=18,weight='bold')
    f.text(.046,.863,note,size=11,color=STEEL)


def performance():
    f,axs=plt.subplots(1,3,figsize=(12,5.6))
    f.subplots_adjust(left=.16,right=.965,bottom=.22,top=.685,wspace=.31)
    heading(f,'Which signals does the veto remove?',
            'Change in pass rate from the previous search, in percentage points. Each sample has six pairs of Hanford and Livingston files.')
    for j,(tag,name) in enumerate(zip(['mergers','rich','extra'],['Merger dates','Glitch-heavy dates','Fresh confirmation'])):
        a=axs[j]
        stats={(r['kind'],r['method']):r for r in rows(tag,'changes') if r['reference']=='previous' and r['snr']=='0'
               and r['mode']=='matched' and r['sample']=='regular'}
        n=stats['log','soft']['n']
        a.set_title(name,loc='left',pad=21,fontsize=12)
        a.text(0,1.02,f'{int(n):,} placements per family',transform=a.transAxes,color=STEEL,fontsize=9)
        a.set(xlim=(-12,6),ylim=(-.5,4.5),xticks=[-10,-5,0,5],yticks=[])
        a.tick_params(pad=5)
        a.grid(axis='x',color=GRAY,alpha=.72)
        a.axvline(0,color=INK,lw=.85)
        a.axhline(1.5,color=GRAY,lw=1)
        for i,(k,label) in enumerate(zip(['log','power','clock','binary','heavy'],
             ['Log chirps','Power laws','Clock sweeps','Lighter binaries','Heavier binaries'])):
            y=4-i
            if j==0:a.text(-.06,y,label,transform=a.get_yaxis_transform(),ha='right',va='center',weight='bold')
            for m,dy,c in [('combined',.14,RUST),('soft',-.14,TEAL)]:
                r=stats[k,m]
                q,h,l=[float(r[v]) for v in ('change_pp','high','low')]
                a.plot([l,h],[y+dy,y+dy],color=c,lw=2.2,solid_capstyle='round')
                a.scatter(q,y+dy,s=44,color=c,edgecolor='white',linewidth=.75,zorder=3)
    for x,label,c in [(.05,'Hard veto',RUST),(.18,'Soft veto',TEAL)]:
        f.text(x,.099,'●',color=c,fontsize=13)
        f.text(x+.022,.101,label,color=c,weight='bold')
    f.text(.32,.102,'Higher is better for chirps. Lower is better for binaries. Lines show 95% paired file bootstrap intervals.',size=9.4,color=STEEL)
    f.text(.05,.048,'Time-slide rates were matched separately within each sample. The soft rule was developed after the first merger results.',color=STEEL)
    save(f,'recovery')


def tradeoff():
    f,(a,b)=plt.subplots(1,2,figsize=(11.6,5.4))
    f.subplots_adjust(left=.094,right=.96,bottom=.25,top=.72,wspace=.28)
    heading(f,'What happens when a chirp overlaps a glitch?',
            'Six glitch-heavy O3a file pairs. Each search passed 176 of 105,688 shifted seconds, about six per hour.')
    rec=rows('rich','sensitivity')
    bg=rows('rich','rates')
    y=np.arange(3)
    for i,(m,c,n) in enumerate(zip(SEARCH,COLORS,NAMES)):
        h=[int(next(r for r in bg if r['method']==m and r['mode']=='matched' and r['scope']==k)['hits'])
             for k in ('glitch','glitch_slide')]
        x=np.arange(2)+(i-1)*.24
        a.bar(x,h,width=.19,color=c)
        for j,q in enumerate(h):a.text(x[j],q+1,str(q),ha='center',weight='bold',color=c)
        z=[int(next(r for r in rec if r['method']==m and r['mode']=='matched' and r['sample']=='on_glitch' and
            r['kind']==k and r['snr']=='0')['hits']) for k in ('log','power','clock')]
        b.plot(y,z,'o',color=c,ms=7)
        for j,q in enumerate(z):
            b.text(j+(.065 if i!=2 else -.065),q,str(q),ha='left' if i!=2 else 'right',va='center',weight='bold',color=c,fontsize=9.5)
        f.text(.084+.215*i,.129,'●',color=c,fontsize=13)
        f.text(.105+.215*i,.131,n,color=c,weight='bold')
    a.set_title('Labeled noise passing the search',loc='left',pad=12,fontsize=12)
    a.set(ylim=(0,49),xticks=[0,1],xticklabels=['Unshifted\n665 seconds','Shifted\n4,079 pairs'],ylabel='Passing tiles')
    b.set_title('Chirps added on top of glitches',loc='left',pad=12,fontsize=12)
    b.set(ylim=(504,562),xlim=(-.48,2.48),xticks=y,xticklabels=['Log chirps','Power laws','Clock sweeps'],ylabel='Recoveries out of 665')
    for ax in (a,b):
        ax.grid(axis='y',color=GRAY,alpha=.8)
        ax.set_axisbelow(True)
        ax.tick_params(pad=6)
    f.text(.05,.047,'Slides reuse physical glitches. A trigger in the same second as a label does not establish that the glitch caused it.',color=STEEL)
    save(f,'glitches')


if __name__=='__main__':
    tradeoff()
    performance()
