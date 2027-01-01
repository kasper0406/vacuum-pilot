"""Generate publication figures from archived tables and the toy waveform equations."""
import sys
import numpy as np
from matplotlib import pyplot as plt
from matplotlib.ticker import PercentFormatter
from survey import d,OUT,read,HIGH
from radiation import polarizations,KINDS,LEVELS
from analysis import exposure

INK = '#173149'
TEAL = '#087F75'
BLUE = '#236BB3'
PINK = '#AB3B65'
GOLD = '#B65711'
GRID = '#DCE5EC'
NAMES = ['Log chirp','Power law','Frequency² weighting','Second derivative']
COLORS = [TEAL,BLUE,GOLD,PINK]
plt.rcParams.update({'font.size':10,'axes.labelcolor':INK,'text.color':INK,
    'axes.titleweight':'bold','axes.titlepad':11,'axes.labelpad':7,'axes.edgecolor':GRID,
    'xtick.color':INK,'ytick.color':INK,'xtick.major.size':0,'ytick.major.size':0,
    'axes.spines.right':False,'axes.spines.top':False,'legend.frameon':False,
    'axes.axisbelow':True,'figure.dpi':115,'savefig.dpi':180,'pdf.fonttype':42})


def finish(fig,name):
    for fmt in ('png','pdf'):
        metadata = {'CreationDate':None,'ModDate':None} if fmt=='pdf' else {}
        fig.savefig(OUT/(name+'.'+fmt),bbox_inches='tight',facecolor='white',metadata=metadata)
    plt.close(fig)


def head(fig,title,subtitle):
    fig.text(.055,.972,title,size=17,weight='bold',va='top')
    fig.text(.055,.892,subtitle,size=10.6,va='top')


def example():
    data = read(OUT/'clock_comparison.csv')
    fig = plt.figure(figsize=(11.4,5.3))
    head(fig,'The same accelerating phase can produce two different waves',
         'An imposed quadrupole emphasizes the fast end of the sweep when differentiated twice.')
    grid = fig.add_gridspec(2,2,left=.073,right=.97,top=.74,bottom=.15,
                            width_ratios=(1.34,1),wspace=.31,hspace=.47)
    h,_ = polarizations(1.7,6.,0.,0.)
    v = np.fft.irfft(h[:,0],n=8*d.N,axis=1)*(8*d.FS)
    t = np.arange(-8*d.N,0)*1000/(8*d.FS)
    for i,(j,label,color) in enumerate([(1,'Assign phase directly to strain',BLUE),
                                         (3,'Differentiate the imposed moment twice',PINK)]):
        ax = fig.add_subplot(grid[i,0])
        ax.plot(t,v[j],lw=1.6,color=color)
        ax.axhline(0,color=INK,lw=.5,alpha=.4)
        ax.set(xlim=(-135,2),ylim=(-12.5,12.5),yticks=[],ylabel='Strain')
        ax.set_title(label,loc='left',size=11)
        if i:
            ax.set_xlabel('Time from the 350 Hz crossing (ms)')
        else:
            ax.set_xticklabels([])
    ax = fig.add_subplot(grid[:,1])
    ax.set_title('Match to 128 simulated clock sweeps',loc='left',size=11)
    for k,color,title in [('direct_bank',BLUE,'Bank, direct'),('derivative_bank',PINK,'Bank, derivative'),
                          ('derivative_fit',TEAL,'Fitted law, derivative')]:
        vals = sorted(float(a[k]) for a in data)
        ax.plot(np.arange(1,129),vals,color=color,lw=2.3,label=f'{title}  {np.median(vals):.4f}')
    ax.set(xlim=(1,128),ylim=(.68,1.012),yticks=[.7,.8,.9,1.],xlabel='Example rank within each curve',
           ylabel='Normalized match')
    ax.grid(axis='y',color=GRID)
    ax.legend(loc='lower right',fontsize=9,title='Median match',title_fontsize=9)
    finish(fig,'clocks')


def observed():
    rows = read(OUT/'shifts.csv')
    hours = sum(exposure().values())/3600
    q = float(rows[0]['maximum'])
    bg = np.array([float(a['maximum']) for a in rows[1:]])
    figs = plt.figure(figsize=(11.5,5.25))
    head(figs,'How unusual was the strongest coincidence?',
        f'Each search covers the same {hours:.2f} hours. The 45 shifted searches reuse the detector data.')
    gs = figs.add_gridspec(1,2,left=.075,right=.975,bottom=.18,top=.73,wspace=.28)
    a = figs.add_subplot(gs[0])
    x = np.arange(1,len(bg)+1)
    a.scatter(x,np.sort(bg),s=29,c=BLUE,zorder=3,label='Shifted maximum')
    a.axhline(q,c=PINK,lw=1.9,label=f'Real maximum   {q:.2f}')
    a.axhline(HIGH,c=INK,ls='--',lw=1.4,label='Rate threshold   25')
    a.set_title(f'{sum(bg>=q)} of 45 shifted maxima reached the real score',loc='left',size=11)
    a.grid(axis='y',color=GRID)
    a.set(xlim=(-1,47),xlabel='Shifted searches, sorted by maximum',ylabel='Highest score')
    a.margins(y=.18)
    a.legend(fontsize=9,loc='best',facecolor='white',frameon=True,framealpha=.9,edgecolor='none')
    a = figs.add_subplot(gs[1])
    a.set_title('Recovery at the fixed rate threshold',loc='left',size=11)
    eff = read(OUT/'limits.csv')
    for j,k in enumerate(KINDS):
        y = np.array([float(row['efficiency']) for row in eff if row['kind']==k])
        a.plot(LEVELS,y,color=COLORS[j],lw=1.9,ls=['-','--',':','-.'][j],
               marker='o^sD'[j],markersize=5,label=NAMES[j])
    a.grid(axis='y',color=GRID)
    a.set(xscale='log',xticks=LEVELS,xticklabels=['0.5','1','2','5','10'],ylim=(0,1.03),
          xlabel=r'Strain at Earth  $h_{\mathrm{rss}}$  ($10^{-22}$ Hz$^{-1/2}$)',ylabel='Recovered injections')
    a.minorticks_off()
    a.yaxis.set_major_formatter(PercentFormatter(1))
    a.legend(loc='best',fontsize=9)
    finish(figs,'search')


def comparison():
    rows = read(OUT/'challenge.csv')
    fig,axes = plt.subplots(1,2,figsize=(11.5,5.25))
    fig.subplots_adjust(left=.085,right=.97,bottom=.17,top=.735,wspace=.32)
    head(fig,'What changed with 72 more templates?',
         f'Both banks admitted {int(rows[0]["shift_count"]):,} shifted seconds each ({float(rows[0]["shift_rate"]):.2f} per hour). This comparison uses artificial signals only.')
    ax = axes[0]
    ax.set_title('Twice-differentiated quadrupole',loc='left',size=11)
    for k,lab,c in [('base','Original bank',INK),('extra','Extended bank',PINK)]:
        y = [float(a[k]) for a in rows if a['kind']=='derivative']
        ax.plot(LEVELS,y,lw=2,marker='o',ms=5,color=c,label=lab)
    ax.set(xscale='log',xticks=LEVELS,xticklabels=['0.5','1','2','5','10'],
           xlabel=r'Strain at Earth  $h_{\mathrm{rss}}$  ($10^{-22}$ Hz$^{-1/2}$)',
           ylabel='Recovered injections',ylim=(0,1.03))
    ax.minorticks_off()
    ax.grid(axis='y',color=GRID)
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.legend(fontsize=9)
    ax = axes[1]
    ax.set_title('Binary mergers mistaken for chirps',loc='left',size=11)
    for j,(k,lab,c) in enumerate([('base','Original bank',INK),('extra','Extended bank',PINK)]):
        y = [float(a[k]) for a in rows if a['kind'] in ('light','heavy')]
        bars = ax.bar(np.arange(2)+.18*(2*j-1),y,.33,label=lab,color=c)
        ax.bar_label(bars,labels=[f'{v:.2%}' for v in y],padding=4,size=9)
    ax.set(xticks=[0,1],xticklabels=['35–100 solar masses','105–260 solar masses'],ylabel='Merger pass fraction')
    ax.set_ylim(0,ax.get_ylim()[1]*1.3)
    ax.grid(axis='y',color=GRID)
    ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=1))
    ax.legend(fontsize=9)
    finish(fig,'comparison')


if __name__ == '__main__':
    example()
    if '--example' not in sys.argv:
        observed()
        comparison()
