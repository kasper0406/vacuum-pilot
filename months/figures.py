"""Generate figures from the archived reports."""
import sys
import numpy as np
from matplotlib import pyplot as plt
from matplotlib.ticker import PercentFormatter,MaxNLocator
from sample import RESULT
from forward import read

INK,BLUE,RED,GOLD,GREEN,GRID = '#18354C','#2368A7','#AE355B','#A45918','#007F72','#DFE7EF'
plt.rcParams.update({'font.size':10,'axes.labelcolor':INK,'text.color':INK,
    'axes.titleweight':'bold','axes.titlepad':11,'axes.labelpad':6,'axes.edgecolor':GRID,
    'xtick.color':INK,'ytick.color':INK,'xtick.major.size':0,'ytick.major.size':0,
    'axes.spines.right':False,'axes.spines.top':False,'legend.frameon':False,
    'axes.axisbelow':True,'figure.dpi':110,'savefig.dpi':145,'pdf.fonttype':42})


def finish(fig,name):
    for fmt in ('png','pdf'):
        meta = {'CreationDate':None,'ModDate':None} if fmt=='pdf' else {}
        fig.savefig(RESULT/(name+'.'+fmt),bbox_inches='tight',facecolor='white',metadata=meta)
    plt.close(fig)


def head(fig,title,subtitle):
    fig.text(.05,.97,title,size=17,weight='bold',va='top')
    fig.text(.05,.89,subtitle,size=10,va='top')


def validation():
    table = read(RESULT/'validation_pairs.csv')
    fig,axes = plt.subplots(1,2,figsize=(11.5,5.2))
    fig.subplots_adjust(left=.085,right=.97,bottom=.17,top=.685,wspace=.23)
    head(fig,'Do long sweeps survive in independent LIGO noise?',
         '864 artificial waves per group. Both sets of templates admit 1,531 accidental matches in 1,530.75 hours of shifted data.')
    for j,(level,tag) in enumerate([(1.,'Lower strain'),(2.,'Higher strain')]):
        a = axes[j]
        rows = {t['kind']:t for t in table if t['mode']=='matched' and float(t['level'])==level}
        for k,key,c,label in [(0,'bank174',BLUE,'174 shapes'),(1,'bank302',GREEN,'302 shapes')]:
            values = [int(rows[name+'_clock'][key])/864 for name in ('short','medium','long')]
            bars = a.bar(np.arange(3)+(.195 if k else -.195),values,width=.36,color=c,label=label)
            a.bar_label(bars,labels=[f'{v:.1%}' for v in values],padding=4,size=9)
        a.set_title(tag+f'    ·    {int(level)} × 10⁻²² Hz⁻¹ᐟ²',loc='left',size=11)
        a.set(xticks=np.arange(3),xticklabels=['7.4','17–18','33–39'],xlabel='Cycles between 35 and 350 Hz',
              ylim=(0,1.08),yticks=np.arange(0,1.01,.2))
        a.yaxis.set_major_formatter(PercentFormatter(1))
        a.grid(axis='y',color=GRID)
    axes[0].set_ylabel('Clock sweeps recovered')
    axes[0].legend(loc='lower left',ncol=2,fontsize=10,bbox_to_anchor=(-.05,1.13),borderaxespad=0.)
    finish(fig,'validation')


def survey():
    data = read(RESULT/'shifts.csv')
    fig,axes = plt.subplots(1,2,figsize=(11.6,5.25))
    fig.subplots_adjust(left=.085,right=.97,bottom=.18,top=.695,wspace=.265)
    head(fig,'How unusual were the LIGO coincidences?',
         'Each blue point is a complete 62.36-day search with Livingston shifted in time. The line shows the result at real timing.')
    for j,(key,title,y) in enumerate([('above25','Seconds above score 25','Count'),
                                    ('maximum','Highest score in the entire search','Score (log scale)')]):
        a = axes[j]
        real = float(data[0][key])
        noise = np.sort([float(t[key]) for t in data[1:]])
        a.set_title(title,loc='left',size=11)
        a.scatter(np.arange(1,46),noise,c=BLUE,zorder=3,s=26)
        a.axhline(real,c=RED,lw=1.7)
        a.set(xlim=(0,46),xlabel='Shifted searches, sorted by result',ylabel=y)
        if j==0:
            a.set(ylim=(0,30))
            label = f'Real count  {int(real)}'
        else:
            a.set(yscale='log',ylim=(22,12000))
            label = f'Real maximum  {real:,.1f}'
            a.set_yticks([30,100,300,1000,3000,10000],['30','100','300','1,000','3,000','10,000'])
            a.minorticks_off()
        a.text(.03,real,label,color=RED,ha='left',va='bottom',transform=a.get_yaxis_transform(),
               bbox=dict(facecolor='white',edgecolor='none',pad=.5),size=10,weight='bold')
        a.text(.0,1.14,f'{sum(noise>=real)} of 45 shifts equaled or exceeded the real result',
               transform=a.transAxes,color=BLUE,size=10)
        a.grid(axis='y',color=GRID)
    finish(fig,'survey')


def bursts():
    rows = read(RESULT/'spectra.csv.gz')
    times = np.unique([float(a['ms']) for a in rows])
    hz = np.unique([float(a['hz']) for a in rows])
    fig,axes = plt.subplots(2,1,figsize=(11.6,6.35),sharex=True)
    fig.subplots_adjust(left=.08,right=.83,bottom=.12,top=.74,hspace=.41)
    head(fig,'The strongest coincidence in the survey',
        'Power relative to each frequency’s median over 64 seconds. Dashed lines mark the fitted peaks. Arrows mark Gravity Spy records.')
    item = read(RESULT/'tail_real.csv')[0]
    for j,(site,key,label) in enumerate([('Hanford','H1','Koi Fish'),('Livingston','L1','Repeating Blips')]):
        a = axes[j]
        power = np.array([float(t[site]) for t in rows]).reshape(len(times),len(hz)).T
        im = a.pcolormesh(times,hz,power,shading='nearest',vmin=0,vmax=32,cmap='magma',rasterized=True)
        a.set_title(site,loc='left',size=11)
        dt = float(item['delay_ms']) if j else 0
        a.axvline(dt,color='#7CFFFA',lw=1,ls='--')
        tag = dt+float(item[key+'_dt_ms'])
        labelx = tag+220 if j else tag+125
        a.annotate(label,xy=(tag,397),xytext=(labelx,445),color=INK,fontsize=9.5,ha='center',
                   annotation_clip=False,arrowprops=dict(arrowstyle='->',color=INK,lw=1.1))
        a.set(yticks=[50,150,250,350],ylabel='Frequency (Hz)',ylim=(30,405))
    axes[-1].set_xlabel('Time from the Hanford peak (milliseconds)')
    c = fig.colorbar(im,cax=fig.add_axes([.858,.12,.016,.62]))
    c.set_label('Relative power (dB)')
    finish(fig,'strongest')


def limits():
    data = read(RESULT/'limits.csv')
    families = [('long_clock','33–39 cycle sweep'),('long_quadrupole','33–39 cycle quadrupole'),
                ('clock','Random clock sweep'),('quadrupole','Random quadrupole'),('pulsed','Pulse train')]
    fig,axes = plt.subplots(1,2,figsize=(11.7,5.5))
    fig.subplots_adjust(left=.235,right=.96,bottom=.145,top=.715,wspace=.18)
    head(fig,'What kinds of waves could the survey detect?',
         'Each estimate uses 6,368 placements. The upper bounds count all 18 passing seconds as possible arrivals.')
    levels = [(1.,GOLD,'1 × 10⁻²² Hz⁻¹ᐟ²'),(2.,GREEN,'2 × 10⁻²² Hz⁻¹ᐟ²')]
    for j,(key,title) in enumerate([('recovery','Fraction recovered'),('upper90_day','90% upper limit on arrivals per day')]):
        ax = axes[j]
        for k,(level,color,label) in enumerate(levels):
            table = {a['kind']:float(a[key]) for a in data if float(a['level'])==level}
            v = np.array([table[key_] for key_,_ in families])
            bars = ax.barh(np.arange(len(v))+(.18 if k else -.18),v,height=.33,color=color,label=label)
            ax.bar_label(bars,labels=[f'{a:.1%}' if not j else f'{a:.2f}' for a in v],padding=4,size=9)
        ax.set(yticks=np.arange(5),yticklabels=[label if not j else '' for key_,label in families])
        ax.set_title(title,loc='left',size=11)
        ax.invert_yaxis()
        if not j:
            ax.set_xlim(0,1.15)
            ax.xaxis.set_major_formatter(PercentFormatter(1))
        else:
            ax.set_xlim(0,2.)
        ax.grid(axis='x',color=GRID)
    axes[0].legend(loc='lower left',ncol=2,fontsize=10,bbox_to_anchor=(-.04,1.105))
    finish(fig,'limits')


if __name__=='__main__':
    validation()
    if '--validation' not in sys.argv:
        survey()
        bursts()
        limits()
