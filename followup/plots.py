"""Rebuild the study figures from the distributed results."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

OUT=Path(__file__).resolve().parent/'results'
INK='#1a3043'
GRAY='#50677b'
TEAL='#00786f'
OCHRE='#b7531c'
BLUE='#2d68b0'
plt.rcParams.update({'text.color':INK,'font.size':10,'axes.titleweight':'bold',
     'axes.titlelocation':'left','axes.titlepad':13,'axes.titlesize':13,'axes.labelcolor':GRAY,
     'axes.spines.top':False, 'axes.spines.right':False,'axes.edgecolor':'#cadae0',
     'xtick.color':GRAY,'ytick.color':GRAY,'xtick.major.size':0,'ytick.major.size':0,
     'legend.frameon':False,'legend.fontsize':9,'lines.linewidth':2.0,'pdf.fonttype':42})


def table(name):
    return np.genfromtxt(OUT/(name+'.csv'),names=True, delimiter=',',dtype=None,encoding='utf-8')


def save(fig, name):
    for suffix in ('png','pdf'):
        fig.savefig(OUT/(name+'.'+suffix),dpi=180,facecolor='white')
    plt.close(fig)


def decorate(ax):
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#e0eaef',lw=.8)
    ax.tick_params(pad=6)


def physics():
    fig,axes=plt.subplots(2,2,figsize=(11,9.3),gridspec_kw={'wspace':.27,'hspace':.46})
    fig.subplots_adjust(left=.085,right=.963,bottom=.115,top=.877)
    fig.text(.067,.945,'Light propagation in two geometries from Paper III',fontsize=19,weight='bold')
    ax,ext=axes[0]
    ax.set_title('A   A turning ray in the spherical gas')
    a=table('ray')
    x,y=a['rescaled_radius']*np.array([np.cos(a['phi']),np.sin(a['phi'])])
    j=a['rescaled_radius'].argmin()
    ax.add_patch(plt.Circle((0,0),a['rescaled_radius'][-1],ec=GRAY,ls='--',lw=1,fill=False))
    ax.set(aspect='equal',xlim=(-.87,1.56),ylim=(-.87,.87))
    ax.axis('off')
    ax.plot(x[:j+1],y[:j+1],color=BLUE,lw=2.5)
    ax.plot(x[j:],y[j:],color=OCHRE,lw=2.5)
    ax.scatter([0],[0],s=13,c=INK)
    ax.scatter([x[j]],[y[j]],s=32,c=INK,marker='D',zorder=4)
    ax.scatter([x[0],x[-1]],[y[0],y[-1]],c=[BLUE,OCHRE],s=38,zorder=3)
    for i,c in [(145,BLUE),(410,OCHRE)]:
        ax.annotate('',(x[i+4],y[i+4]),(x[i-4],y[i-4]),arrowprops=dict(arrowstyle='-|>',mutation_scale=17,color=c))
    for h,t,c in [(.53,'Inward',BLUE),(.37,'Outward',OCHRE),(.06,'◆  Turn at 0.333',INK),
                  (-.22,'Dashed circle',GRAY),(-.38,'First horizon',GRAY),(-.54,'at 0.764',GRAY)]:
        ax.text(.875,h,t,color=c,fontsize=10)
    ext.set_title('B   Approach to the outer horizon')
    for tag,c,lab in [('matched',TEAL,'Equal shifts'),('asymmetric',OCHRE,'Ratio 0.007')]:
        d=table(tag+'_radial')
        ix=d['s']<=185
        ext.semilogy(d['s'][ix],d['distance_to_C'][ix],label=lab,color=c,lw=2.6)
    ext.set(xlim=(0,180),ylim=(1e-9,20),ylabel='Coordinate gap  Y − y',xlabel='Change in cone label  s')
    ext.legend(loc='lower left')
    decorate(ext)
    a=table('beam32')
    for i,(ax,vp,vm,lim,title,label) in enumerate(zip(axes[1],('Jplus','rate_plus'),('Jminus','rate_minus'),
          ('Jlimit','rate_limit'),('C   Beam widths in the vacuum wave','D   Instantaneous opening speed'),
          ('Displacement per unit angle','Derivative of displacement'))):
        ax.set_title(title)
        ax.plot(a['u'],a[vp],c=BLUE,label='First axis',lw=1.5)
        if i==0:
            ax.plot(a['u'],a[vm],c=OCHRE,label='Second axis',lw=1.5)
        ax.plot(a['u'],a[lim],c=INK,label='Averaged geometry',ls='--',lw=1.5)
        ax.set(xlim=(0,1.8),xticks=[0,.3,.6,.9,1.2,1.5,1.8],xlabel='Affine parameter  u',ylabel=label)
        ax.legend(loc='upper left' if not i else 'lower left')
        decorate(ax)
    fig.text(.066,.043,'A–B   Spherical Einstein–Vlasov solution. Panel A uses rescaled radius, and panel B follows separate radial rays.',fontsize=10,color=GRAY)
    fig.text(.066,.021,'C–D   Exact plane wave at N = 32. The widths nearly agree with the limit while their derivatives keep oscillating.',fontsize=10,color=GRAY)
    save(fig,'optics')


def detector():
    fig,axes=plt.subplots(1,3,figsize=(12,4.65))
    fig.subplots_adjust(left=.071,right=.98,bottom=.28,top=.717,wspace=.25)
    fig.text(.06,.905,'How often did each signal pass as a log chirp?',fontsize=18,weight='bold')
    fig.text(.06,.828,'Independent O3a data   /   The split search targeted 6 false tiles per hour on earlier data.',color=GRAY,fontsize=11)
    plans=[('sensitivity','search','Split search','6.17/h on test slides'),
           ('candidate','split_contrast','Split comparison','5% binary target per known SNR'),
           ('candidate','full_contrast','Full comparison','5% binary target per known SNR')]
    for j,(ax,(name,meth,label,subtitle)) in enumerate(zip(axes,plans)):
        a=table(name)
        ax.set_title(label,pad=21)
        ax.text(0,1.025,subtitle,transform=ax.transAxes,color=GRAY,fontsize=9)
        for k,(kind,col,leg) in enumerate([('log',TEAL,'Log chirp'),('binary',OCHRE,'Binary merger')]):
            d=a[(a['group']=='test')&(a['method']==meth)&(a['kind']==kind)]
            v=d['value']
            xx=np.arange(3)+.175*(2*k-1)
            ax.bar(xx,v,width=.31,color=col,label=leg,zorder=2)
            ax.errorbar(xx,v,yerr=[v-d['low'],d['high']-v],fmt='none',ecolor=INK,elinewidth=1,capsize=2,zorder=3)
            for x,y,h in zip(xx,v,d['high']):
                ax.text(x,h+.027,f'{y*100:.1f}',ha='center',color=col,fontsize=9)
        ax.set(ylim=(0,1.125),xlim=(-.57,2.57),xticks=[0,1,2],xticklabels=['8','12','20'],xlabel='Injected network SNR')
        ax.yaxis.set_major_formatter(PercentFormatter(1))
        decorate(ax)
    axes[0].legend(loc='upper left')
    fig.text(.06,.087,'Left   Time search on 11,240 seconds of held-out noise.   Center and right   Known-candidate tests use the injected SNR.',color=GRAY)
    fig.text(.06,.041,'Each pair shares the same noise and signal strength. Bars show percentages. Whiskers show 95% block bootstrap intervals.',color=GRAY)
    save(fig,'detector')



def confirm():
    fig=plt.figure(figsize=(12,7.6))
    grid=fig.add_gridspec(2,3,left=.073,right=.973,top=.81,bottom=.17,
        height_ratios=(1.34,1),hspace=.71,wspace=.24)
    fig.text(.063,.936,'At the same slide rate, the full band separates the injections better',fontsize=18,weight='bold')
    fig.text(.063,.895,'Three new O3a file pairs   /   Both rules passed 75 of 53,924 time-shifted tiles (5.01 per hour).',color=GRAY,fontsize=11)
    a=table('confirm_trials')
    for j,snr in enumerate([8,12,20]):
        ax=fig.add_subplot(grid[0,j])
        ax.set_title(f'SNR {snr}   ·   {a["count"][a["snr"]==snr][0]} pairs',fontsize=12)
        for k,(kind,col,leg) in enumerate([('log',TEAL,'Log chirp'),('binary',OCHRE,'Binary merger')]):
            d=a[(a['method']!='full_log')&(a['snr']==snr)&(a['kind']==kind)]
            v=d['value']
            xx=np.arange(2)+.174*(2*k-1)
            ax.bar(xx,v,width=.31,color=col,label=leg,zorder=2)
            ax.errorbar(xx,v,yerr=[v-d['low'],d['high']-v],fmt='none',ecolor=INK,elinewidth=1,capsize=2,zorder=3)
            for x,y,h in zip(xx,v,d['high']):
                ax.text(x,h+.028,f'{y*100:.1f}%',ha='center',color=col,fontsize=10)
        ax.set(ylim=(0,1.125),xlim=(-.48,1.48),xticks=[0,1],xticklabels=['Split','Full + contrast'])
        ax.yaxis.set_major_formatter(PercentFormatter(1))
        decorate(ax)
        if j==0:
            ax.legend(loc='upper left')
            ax.set_ylabel('Called log-like')
    fig.text(.063,.433,'Three passing windows with real glitches across the two evaluations',fontsize=13,weight='bold')
    for j,(gps,caption,t0) in enumerate([(1246488647,'L1 Tomte  ·  Split',.7168),
        (1248243412,'H1 Koi Fish  ·  Full + contrast',.53076),
        (1253753329,'L1 Low-frequency blip  ·  Full + contrast',.05859)]):
        ax=fig.add_subplot(grid[1,j])
        d=np.loadtxt(OUT/f'tile_{gps}.csv',delimiter=',')
        im=ax.pcolormesh(d[0,1:],d[1:,0],d[1:,1:],shading='nearest',rasterized=True,cmap='magma',vmin=0,vmax=24)
        ax.axvline(t0,lw=1,color='white',ls='--',alpha=.9)
        ax.set(xlim=(0,1),ylim=(32,400),yticks=[50,150,250,350],xlabel=f'Seconds from GPS {gps}')
        ax.set_title(caption,fontsize=10,pad=8)
        ax.tick_params(pad=5)
        if j==0:
            ax.set_ylabel('Frequency (Hz)')
    cb=fig.colorbar(im,cax=fig.add_axes([.076,.05,.22,.016]),orientation='horizontal',ticks=[0,6,12,18,24])
    cb.ax.tick_params(labelsize=8)
    fig.text(.32,.048,'Power above the adjacent 64 s median (dB). Dashed lines mark catalog times.',fontsize=10,color=GRAY)
    save(fig,'confirmation')


if __name__=="__main__":
    physics()
    detector()
    confirm()
