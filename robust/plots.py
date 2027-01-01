"""Static scientific figures from the archived CSVs. No download needed."""
from pathlib import Path
import csv
import numpy as np
from scipy.interpolate import CubicHermiteSpline
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter,FixedLocator

OUT=Path(__file__).parent/'results'
INK='#142d40'
NAVY='#264d6f'
TEAL='#007969'
ORANGE='#b84f20'
PURPLE='#70458c'
SLATE='#526577'
GRID='#d8e1e6'
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,
    'axes.spines.left':False,'axes.edgecolor':GRID,'axes.labelcolor':SLATE,
    'text.color':INK,'xtick.color':SLATE,'ytick.color':SLATE,
    'font.family':'DejaVu Sans','axes.titleweight':'bold','axes.titlecolor':INK,
    'xtick.major.size':0,'ytick.major.size':0,'pdf.fonttype':42})


def rows(name):
    with (OUT/name).open() as f:return list(csv.DictReader(f))


def save(f,name):
    f.savefig(OUT/(name+'.png'),dpi=165)
    f.savefig(OUT/(name+'.pdf'))
    plt.close(f)


def title(f,a,b):
    f.text(.042,.925,a,fontsize=18,weight='bold')
    f.text(.043,.863,b,fontsize=11,color=SLATE)


def results():
    f,axs=plt.subplots(1,4,figsize=(12.2,5.25))
    f.subplots_adjust(left=.237,right=.975,bottom=.245,top=.706,wspace=.31)
    title(f,'Which signals passed the log-chirp search?',
          'Each search passed 234 of 140,456 shifted seconds (6.00 per hour). Each injection family used the same 2,304 placements.')
    data={(r['kind'],r['method']):r for r in rows('sensitivity.csv') if r['mode']=='matched' and r['snr']=='0'}
    methods=['single','any','robust','dense','transfer']
    names=['Previous veto','Revised veto','Revised + pooled noise','Pool + 36 log shapes','Pool + 36 clock shapes']
    colors=[SLATE,NAVY,TEAL,PURPLE,ORANGE]
    for j,(ax,k,heading,rng,ticks) in enumerate(zip(axs,['log','transfer','binary','heavy'],
             ['Log chirps','Clock sweeps','Lighter binaries','Heavier binaries'],
             [(78,94),(78,94),(1.6,6.6),(5,23)],[[80,85,90],[80,85,90],[2,3,4,5,6],[6,10,14,18,22]])):
        ax.set_title(heading,loc='left',pad=22,fontsize=12)
        ax.text(0,1.025,'Higher is better' if j<2 else 'Lower is better',transform=ax.transAxes,color=SLATE,fontsize=9)
        ax.set(ylim=(-.54,4.54),xlim=rng,xticks=ticks,yticks=[])
        ax.xaxis.set_major_formatter(PercentFormatter(100,decimals=0))
        ax.tick_params(pad=7,labelsize=9)
        ax.grid(axis='x',color=GRID,alpha=.68)
        ax.axhline(1.5,color=GRID,lw=1)
        for i,k2 in enumerate(methods):
            r=data[k,k2]
            m,lo,hi=[float(r[v]) for v in ('percent','low','high')]
            y=4-i
            ax.plot([lo,hi],[y,y],color=colors[i],lw=2.3,solid_capstyle='round')
            ax.scatter(m,y,s=44,color=colors[i],edgecolor='white',linewidth=.75,zorder=3)
            ax.text(hi+.045*(rng[1]-rng[0]),y,f'{m:.1f}%',ha='left',va='center',color=colors[i],fontsize=9.4,weight='bold')
            if not j:ax.text(-.09,y,names[i],transform=ax.get_yaxis_transform(),ha='right',va='center',color=colors[i],fontsize=10.4,weight='bold')
    f.text(.043,.111,'Ranges show 95% bootstrap intervals across six O3a file pairs. Rate matching used the evaluation slides retrospectively.',color=SLATE)
    f.text(.043,.058,'The last two searches retain the revised veto and pooled noise estimate. Their extra templates favor different signal families.',color=SLATE)
    save(f,'recovery')


def sweep():
    f,(ax,bx)=plt.subplots(1,2,figsize=(11.4,5.4))
    f.subplots_adjust(left=.09,right=.96,bottom=.238,top=.732,wspace=.27)
    title(f,'A simple power law follows the simulated sweep',
          'A radial clock in a spherical matter model supplies the timing. The source phase, frequency band and time scale are chosen.')
    case=rows('templates.csv')[11]
    s0,s1,a,c,scale,dur=[float(case[k]) for k in ('start','finish','a','source_cycles_per_s','seconds_per_unit','duration')]
    m=np.loadtxt(OUT/'clocks.csv',delimiter=',',skiprows=1)
    sub=m[m[:,0]==0]
    T=CubicHermiteSpline(sub[:,1],sub[:,3],-sub[:,3]/sub[:,5])
    s=np.linspace(s0,s1,500)
    t=(T(s0)-T(s))*scale
    ax.plot(t*1000,-c/(scale*T(s,1)),color=TEAL,lw=4.5,label='Simulated clock')
    table=rows('surrogate.csv')
    p=float(table[11]['p'])
    tau=dur/(1-10**(-1/p))
    ax.plot(t*1000,35*(1-t/tau)**(-p),color='#ffcb73',linestyle=(0,(4,2)),lw=2.4,label=f'Power law, p = {p:.2f}')
    q=np.linspace(0,a*(1/35-1/350),500)
    ax.plot(q*1000,35/(1-35*q/a),color=PURPLE,lw=2.2,label='Pure log, p = 1')
    ax.set_title('Same band and cycle count',loc='left',pad=12)
    ax.set(xlabel='Time since 35 Hz crossing (ms)',ylabel='Frequency (Hz)',xlim=(0,252),ylim=(0,370))
    ax.legend(loc='upper left',frameon=False,fontsize=10)
    for k,color,label in [('power',TEAL,'Fitted power law'),('log',PURPLE,'Pure log')]:
        v=np.sort([float(r[k]) for r in table if r['group']=='injection'])
        bx.plot(np.linspace(0,100,len(v)),v,color=color,lw=2.5,label=label)
        bx.scatter(50,np.median(v),s=48,facecolor=color,edgecolor='white',zorder=3)
        bx.text(54,np.median(v)-.015,f'{np.median(v):.5f}',color=color,weight='bold')
    bx.set_title('Match across 512 other sweeps',loc='left',pad=12)
    bx.set(xlabel='Percentile of match',ylabel='Noise-weighted match',xlim=(0,100),ylim=(.75,1.015))
    bx.legend(loc='lower right',frameon=False,fontsize=10)
    for z in (ax,bx):
        z.grid(axis='y',color=GRID,alpha=.7)
        z.set_axisbelow(True)
        z.tick_params(pad=6)
    f.text(.043,.098,'The fitted exponent uses the true duration of each simulated sweep. The dots mark median matches after optimizing time and phase.',color=SLATE)
    f.text(.043,.049,'These fits measure shape similarity. The search in LIGO noise uses a fixed bank, with no access to the injected parameters.',color=SLATE)
    save(f,'surrogate')


if __name__=='__main__':
    results()
    sweep()
