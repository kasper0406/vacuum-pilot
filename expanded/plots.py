"""Replot from the archived, public-data-derived products. No raw files needed."""
from pathlib import Path
import numpy as np
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

OUT=Path(__file__).resolve().parent/'results'
INK='#142e43'
GRAY='#50677b'
TEAL='#00786f'
OCHRE='#b7531c'
BLUE='#2d68b0'
plt.rcParams.update({'text.color':INK,'font.size':10,'axes.titleweight':'bold',
     'axes.titlelocation':'left','axes.titlepad':13,'axes.titlesize':13,'axes.labelcolor':GRAY,
     'axes.spines.top':False, 'axes.spines.right':False,'axes.edgecolor':'#cadae0',
     'xtick.color':GRAY,'ytick.color':GRAY,'xtick.major.size':0,'ytick.major.size':0,
     'legend.frameon':False,'legend.fontsize':9,'lines.linewidth':2.2,'pdf.fonttype':42})


def table(name):
    with (OUT/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


def frame(title,subtitle):
    fig,ax=plt.subplots(1,2,figsize=(11.8,5.3),gridspec_kw={'wspace':.32})
    fig.subplots_adjust(left=.085,right=.967,bottom=.245,top=.72)
    fig.text(.06,.91,title,fontsize=18,weight='bold')
    fig.text(.06,.842,subtitle,color=GRAY,fontsize=11)
    for a in ax:
        a.set_axisbelow(True)
        a.grid(axis='y',color='#e0eaef',lw=.8)
        a.tick_params(pad=6)
    return fig,ax


def save(fig,name):
    for suffix in ('png','pdf'):
        fig.savefig(OUT/(name+'.'+suffix),dpi=170,facecolor='white')
    plt.close(fig)


def performance():
    fig,(a,b)=frame('The extra veto kept every standard log recovery in the fresh test',
         'Equal-rate comparison   /   202 of 121,272 shifted seconds per method, or 6.00 per hour after retrospective matching.')
    methods=['base','mass','direct','guard']
    names=['Original\n30','Mass only\n78','Direct\n390','Guarded\n390']
    colors=[GRAY,BLUE,OCHRE,TEAL]
    for ax,kind,title in [(a,'log','Log chirps recovered'),(b,'heavy','Heavy binaries mistaken for logs')]:
        ax.set_title(title)
        ax.set(ylim=(0,100 if kind=='log' else 70),xticks=range(4),xticklabels=names,xlim=(-.55,3.55))
        ax.yaxis.set_major_formatter(PercentFormatter(100))
        for i,m in enumerate(methods):
            r=next(r for r in table('trials') if r['mode']=='matched' and r['method']==m and r['snr']=='0' and r['kind']==kind)
            v,lo,hi=[float(r[k]) for k in ('percent','low','high')]
            ax.bar(i,v,color=colors[i],width=.66)
            ax.errorbar(i,v,yerr=[[v-lo],[hi-v]],fmt='none',ecolor=INK,elinewidth=1.3,capsize=3)
            ax.text(i,hi+1.6,f'{v:.1f}%',ha='center',color=colors[i],weight='bold')
    fig.text(.06,.088,'Each panel uses 4,710 injections. Whiskers resample six GPS files, keeping methods paired and rematching the slide rate.',color=GRAY)
    fig.text(.06,.044,'With thresholds frozen on earlier dates, original and guarded each recovered 3,907 logs and passed 27 unshifted noise tiles.',color=GRAY)
    save(fig,'comparison')


def clocks():
    fig,(a,b)=frame('A steady source slows down for the fixed-radius receiver',
        'Ideal radial flashes in the spherical matter model   /   All times are in units of the receiver radius, with c = 1.')
    for tag,color,name in [('matched',TEAL,'Equal shifts'),('asymmetric',OCHRE,'Shift ratio 0.007')]:
        d=np.genfromtxt(OUT/f'clock_{tag}_256.csv',delimiter=',',names=True)
        x=d['s']/np.log(10)
        keep=x<=12.1
        a.semilogy(x[keep],10**d['log10_frequency_ratio'][keep],color=color,
                   label=name,ls='-' if tag=='matched' else '--')
        b.semilogy(x[keep],d['log_phase_gain'][keep]/d['remaining_receiver'][keep],color=color,
                   label=name,ls='-' if tag=='matched' else '--')
    for ax in (a,b):
        ax.set(xlim=(0,12),xticks=range(0,13,2),xlabel='−log₁₀ of remaining emission time')
    a.set_title('Constant emission frequency')
    a.set_ylabel('Received / emitted frequency')
    b.set_title('One emitted cycle per unit of s')
    b.set_ylabel('Received cycles per receiver time unit')
    a.legend(loc='lower left')
    b.legend(loc='upper left')
    fig.text(.06,.086,'Each step of one on the horizontal axis divides the central time remaining by ten. The two profiles almost coincide early on.',color=GRAY)
    fig.text(.06,.042,'The rising frequency on the right requires a logarithmic phase at emission. These curves describe test light at finite radius.',color=GRAY)
    save(fig,'clocks')


def timing():
    vals=table('timing_recovery')
    fig,(a,b)=frame('A timing stress test using the two spherical profiles',
        'The source phase was set by hand. Each signal was rescaled to sweep from 35 to 350 Hz at network SNR 12.')
    shapes=np.genfromtxt(OUT/'timing_shapes.csv',names=True,delimiter=',')
    for i,c,label,off in [(6,TEAL,'Transferred phase',1.25),(7,GRAY,'Pure log control',-1.25)]:
        a.plot(1000*shapes['time'],shapes[f'wave{i}']+off,color=c,lw=1.35)
        a.text(-245,off+1.08,label,c=c,fontsize=9)
    a.set(yticks=[],ylim=(-2.58,3.05),xlim=(-250,0),xlabel='Milliseconds before the end of the sweep')
    a.set_title('Late segment, shift ratio 0.007')
    b.set_title('Recovery with the guarded veto')
    b.set(ylim=(0,114),xticks=range(4),xticklabels=['Equal\nearly','Equal\nlate','0.007\nearly','0.007\nlate'])
    b.set_yticks([0,25,50,75,100])
    b.yaxis.set_major_formatter(PercentFormatter(100))
    for j,c in enumerate([TEAL,GRAY]):
        for i,r in enumerate(vals[j::2]):
            y=100*int(r['guard'])/int(r['n'])
            x=i+(2*j-1)*.19
            b.bar(x,y,color=c,width=.34)
            b.text(x,y+2,f'{y:.1f}',color=c,fontsize=8,ha='center')
    fig.text(.06,.09,'Teal uses the simulated receiver clock. Gray uses a pure log chirp with the same cycle count. Each shape has 348 placements.',color=GRAY)
    fig.text(.06,.045,'The two traces have arbitrary amplitude and vertical offset. The spherical calculation provides timing only.',color=GRAY)
    save(fig,'timing')


if __name__=='__main__':
    performance()
    clocks()
    timing()
