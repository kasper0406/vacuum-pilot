"""Visual summaries based on model waveforms and the archived scores."""
import sys
import numpy as np
from matplotlib import pyplot as plt
from matplotlib.ticker import PercentFormatter,MaxNLocator
from inputs import RESULT
from forward import s,models,read,d,STRENGTH,CUT
from tables import exposures

INK,BLUE,RED,GOLD,GREEN,GRID = '#18354C','#2368A7','#AE355B','#A45918','#007F72','#DFE7EF'
STYLES = [('clock','Clock sweep',BLUE),('quadrupole','Quadrupole',RED),('pulsed','Pulse train',GREEN)]
plt.rcParams.update({'font.size':10,'axes.labelcolor':INK,'text.color':INK,
    'axes.titleweight':'bold','axes.titlepad':11,'axes.labelpad':6,'axes.edgecolor':GRID,
    'xtick.color':INK,'ytick.color':INK,'xtick.major.size':0,'ytick.major.size':0,
    'axes.spines.right':False,'axes.spines.top':False,'legend.frameon':False,
    'axes.axisbelow':True,'figure.dpi':110,'savefig.dpi':150,'pdf.fonttype':42})


def finish(fig,name):
    for fmt in ('png','pdf'):
        metadata = {'CreationDate':None,'ModDate':None} if fmt=='pdf' else {}
        fig.savefig(RESULT/(name+'.'+fmt),bbox_inches='tight',facecolor='white',metadata=metadata)
    plt.close(fig)


def head(fig,title,subtitle):
    fig.text(.055,.972,title,size=17,weight='bold',va='top')
    fig.text(.055,.897,subtitle,size=10.4,va='top')


def example():
    # A specific illustrative model, generated independently of the noise.
    q,duration = models(5,6.,7.,.3,0.,35.,350.,.25,.1,3.,0.)
    h = np.fft.irfft(q[:,0],n=8*d.N,axis=-1)*8*d.FS
    t = np.arange(-8*d.N,0)*1000/(8*d.FS)
    fig,ax = plt.subplots(3,1,figsize=(10.7,5.7))
    fig.subplots_adjust(left=.205,top=.785,bottom=.132,right=.97,hspace=.22)
    head(fig,'Three signals from one simulated clock',
        'Each example has the same total strain. The timing comes from simulated pulses. The radiation model is an assumption.')
    lim = np.max(abs(h[:3]))*1.10
    for j,(_,label,color) in enumerate(STYLES):
        a = ax[j]
        a.set(xlim=(-duration*1000-1,2),ylim=(-lim,lim),yticks=[])
        a.plot(t,h[j],color=color,lw=1.6)
        a.text(-.025,.50,label,color=color,transform=a.transAxes,ha='right',va='center',weight='bold',size=11)
        a.axhline(0,color=INK,lw=.6,alpha=.3)
        a.grid(axis='x',color=GRID)
        a.spines['left'].set_visible(False)
        if j<2:
            a.set_xticklabels([])
    ax[-1].set_xlabel('Time from the 350 Hz crossing (milliseconds)')
    finish(fig,'signals')


def survey():
    data = read(RESULT/'shifts.csv')
    duration = sum(exposures().values())/3600
    peak = float(data[0]['maximum'])
    bg = np.sort([float(a['maximum']) for a in data[1:]])
    fig,axes = plt.subplots(1,2,figsize=(11.5,5.3))
    fig.subplots_adjust(left=.075,right=.975,bottom=.175,top=.73,wspace=.31)
    head(fig,'A search for accelerating signals in LIGO O3b',
        f'The strain search covers {duration:.2f} hours. Each time shift reuses those same observations to measure accidental coincidences.')
    a = axes[0]
    a.set_title(f'{sum(bg>=peak)} of 45 shifted searches reached the real peak',loc='left',size=11)
    a.scatter(np.arange(1,46),bg,color=BLUE,s=28,label='Shifted maximum',zorder=3)
    a.axhline(peak,color=RED,lw=1.9,label=f'Real maximum   {peak:.2f}')
    a.axhline(CUT,color=INK,lw=1.2,ls='--',label='Rate threshold   25')
    a.set(xlabel='Shifted searches, sorted by maximum',ylabel='Highest score',xlim=(-1,47))
    a.grid(axis='y',color=GRID)
    a.legend(loc='best',fontsize=9,frameon=True,facecolor='white',edgecolor='none')
    a.margins(y=.20)
    a = axes[1]
    a.set_title('Signals recovered at the fixed rate threshold',loc='left',size=11)
    data = read(RESULT/'limits.csv')
    for j,(kind,tag,color) in enumerate(STYLES):
        y = [float(t['timed_eff']) for t in data if t['kind']==kind]
        a.plot(STRENGTH,y,ms=5.5,marker='o^s'[j],lw=1.9,color=color,label=tag)
    a.set(xscale='log',xticks=STRENGTH,xticklabels=['0.5','1','2','5'],ylim=(0,1.04),
        xlabel=r'Received strain  $h_{\mathrm{rss}}$  ($10^{-22}$ Hz$^{-1/2}$)',ylabel='Recovery fraction')
    a.minorticks_off()
    a.yaxis.set_major_formatter(PercentFormatter(1))
    a.legend(loc='best',fontsize=9)
    a.grid(axis='y',color=GRID)
    finish(fig,'overview')


def controls():
    fig,ax = plt.subplots(figsize=(10.7,5.15))
    fig.subplots_adjust(left=.255,right=.95,top=.76,bottom=.16)
    head(fig,'Can the search tell which way the frequency moves?',
        'Artificial signals at the same received strength. The second test asks whether the rising templates beat their time reversals.')
    rows = read(RESULT/'reversal.csv')
    y = np.arange(5)
    for k,key,c,label in [(0,'weighted_pass',BLUE,'Pass the score threshold'),
                          (1,'weighted_both',GREEN,'Also favor rising frequency')]:
        v = [float(a[key]) for a in rows]
        bars = ax.barh(y+(.19 if k else -.19),v,height=.34,color=c,label=label)
        ax.bar_label(bars,labels=[f'{z:.1%}' for z in v],padding=4,size=9)
    ax.set(yticks=y,yticklabels=['Clock sweep','Quadrupole','Pulse train','Reversed clock sweep','Reversed quadrupole'],
           xlim=(0,1.09),xlabel='Fraction recovered at a received strain of 2 × 10⁻²² Hz⁻¹ᐟ²')
    ax.invert_yaxis()
    ax.xaxis.set_major_formatter(PercentFormatter(1))
    ax.legend(loc='lower left',bbox_to_anchor=(0,1.),ncol=2,fontsize=9)
    ax.grid(axis='x',color=GRID)
    finish(fig,'direction')


def traces():
    data = read(RESULT/'trace.csv')
    peaks = read(RESULT/'peaks.csv')
    fig,axes = plt.subplots(1,2,figsize=(11.5,4.95))
    fig.subplots_adjust(left=.085,right=.97,bottom=.18,top=.72,wspace=.2)
    head(fig,'The strongest two-detector matches',
         'Each panel uses its own template and vertical scale. The curves show matched-filter magnitudes at nearby times.')
    for j,(group,title) in enumerate([('real','Real recordings'),('shift','Shifted recordings')]):
        a = axes[j]
        q = float(next(r['score'] for r in peaks if r['group']==group and r['rank']=='1'))
        v = [r for r in data if r['group']==group]
        a.set_title(f'{title}   ·   score {q:.2f}',loc='left',size=11)
        for k,tag,c in [('H_mag','Hanford',GREEN),('L_mag','Livingston',GOLD)]:
            a.plot([float(t['dt_ms']) for t in v],[float(t[k]) for t in v],color=c,label=tag,lw=1.35)
        a.axvline(0,ls='--',c=INK,alpha=.55,lw=1)
        a.grid(axis='y',color=GRID)
        a.set(xlabel='Time from selected Hanford peak (ms)',xlim=(-125,125))
        a.set_ylim(0,1.16*max(float(t[k]) for t in v for k in ('H_mag','L_mag')))
        a.legend(fontsize=9,loc='best',frameon=True,edgecolor='none')
    axes[0].set_ylabel('Matched-filter magnitude')
    finish(fig,'peaks')


def count_check():
    primary = read(RESULT/'count_scan.csv')
    repl = read(RESULT/'repl_counts.csv')
    raw = [np.array([int(t[key]) for t in data]) for data,key in [(primary,'gt_19'),(repl,'gt19')]]
    fig,axes = plt.subplots(1,2,figsize=(11.5,4.6))
    fig.subplots_adjust(left=.085,right=.97,bottom=.18,top=.715,wspace=.19)
    head(fig,'Do weaker coincidences recur in a separate sample?',
         'Each dot is the count above 19 in one shifted search. The horizontal line shows the count with real detector timing.')
    high = max(q.max() for q in raw)
    for j,(q,title) in enumerate(zip(raw,('Exploratory sample','Independent count test'))):
        a = axes[j]
        a.set_title(title,loc='left',size=11)
        a.scatter(s.SHIFTS[1:],q[1:],s=25,c=BLUE,zorder=3,label=f'Shifted mean   {q[1:].mean():.1f}')
        a.axhline(q[0],lw=1.8,color=RED,label=f'Real count   {q[0]}')
        a.set(ylim=(0,high*1.35),xlabel='Livingston time shift (seconds)',xlim=(6,54))
        a.yaxis.set_major_locator(MaxNLocator(integer=True,nbins=6))
        a.grid(axis='y',color=GRID)
        a.legend(loc='upper left',ncol=2,fontsize=9)
    axes[0].set_ylabel('Seconds above score 19')
    finish(fig,'counts')


def long_examples():
    data = read(RESULT/'paired.csv')
    select = [a for a in data if a['mode']=='matched' and float(a['hrss22'])==2.]
    counts = read(RESULT/'paired_cuts.csv')
    rate = float(counts[0]['rate'])
    fig,axes = plt.subplots(1,2,figsize=(11.5,5.25))
    fig.subplots_adjust(left=.08,right=.98,bottom=.17,top=.69,wspace=.20)
    head(fig,'How does the number of cycles affect recovery?',
        f'192 injections per group at the same strain. Both template sets admit {rate:.2f} accidental matches per hour on shifted data.')
    for j,(kind,tag,color) in enumerate(STYLES[:2]):
        rows = [a for a in select if a['kind']==kind]
        a = axes[j]
        for k,key,c,legend in [(0,'bank174',BLUE,'174 shapes'),(1,'bank302',GREEN,'302 shapes')]:
            values = np.array([int(t[key])/int(t['n']) for t in rows])
            bars = a.bar(np.arange(3)+(.195 if k else -.195),values,width=.36,color=c,label=legend)
            a.bar_label(bars,labels=[f'{v:.1%}' for v in values],padding=4,size=9)
        a.set_title(tag,loc='left',size=11)
        a.set(xticks=np.arange(3),xticklabels=['7.4','17–18','33–39'],xlabel='Cycles between 35 and 350 Hz',
              ylim=(0,1.14),yticks=np.arange(0,1.01,.2))
        a.yaxis.set_major_formatter(PercentFormatter(1))
        a.grid(axis='y',color=GRID)
        a.legend(loc='lower right',ncol=2,fontsize=9,bbox_to_anchor=(1,1.005),borderaxespad=0.)
    axes[0].set_ylabel('Fraction recovered')
    finish(fig,'cycles')


if __name__=='__main__':
    example()
    if '--example' not in sys.argv:
        survey()
        controls()
        traces()
        count_check()
        long_examples()
