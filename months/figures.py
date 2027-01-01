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


if __name__=='__main__':
    validation()
