"""Preserve local matched-filter traces for the winning real and shifted shapes."""
import sys
import numpy as np
from survey import d,r,OUT,save,read,masks,recenter,windows
from analysis import ordered,timing,shape


def extract():
    data = read(OUT/'noise.csv.gz')
    bank = np.concatenate(r.banks()[:3])
    output = []
    for group in ('real','shift'):
        row = ordered([a for a in data if (int(a['shift'])==0)==(group=='real')])[0]
        g,i = int(row['file']),int(row['block'])
        x,blocks,_ = masks(g)
        h,l = [np.array([int(row[k])-g-i-2]) for k in ('second','other')]
        buf = recenter(windows(x,i),h,l)[0]
        w = r.pool(blocks[i])
        k = int(float(row['shape']))
        template = bank[k]
        freq = buf*template.conj()*w
        z = np.fft.ifft(freq,n=d.N*2,norm='forward')
        z /= np.sqrt((w*abs(template)**2).sum(axis=1,keepdims=True))
        t = 3+float(row['sample'])/d.RATE
        lag = float(row['delay'])/d.RATE
        times = np.arange(-240,241)
        norm = abs(z[:,int(t*d.FS*2)+times])
        np.testing.assert_allclose([norm[0,240]**2,norm[1,240+int(lag*d.FS*2)]**2],
            [float(row['win_H']),float(row['win_L'])],rtol=2.e-4)
        for j,y in enumerate(norm.T):
            output.append(dict(group=group,H_time=timing(row)[0],L_time=timing(row)[1],lag_ms=lag*1000,
                offset_ms=times[j]*1000/(d.FS*2),H=y[0],L=y[1],score=row['score'],shape=k))
    save(OUT/'trace.csv',output)


def plot():
    from survey_plots import plt,TEAL,INK,GOLD,GRID,head,finish
    data = read(OUT/'trace.csv')
    fig,axes = plt.subplots(1,2,figsize=(11.5,4.95),sharey=False)
    fig.subplots_adjust(left=.085,right=.97,bottom=.18,top=.72,wspace=.20)
    head(fig,'A strong match in both detectors can also occur by chance',
         'Each panel uses its own template and vertical scale. The vertical lines mark the selected arrival times.')
    for j,key in enumerate(('real','shift')):
        ax = axes[j]
        rows = [a for a in data if a['group']==key]
        s = float(rows[0]['score'])
        name = 'Highest real coincidence' if j==0 else 'Highest shifted coincidence'
        ax.set_title(f'{name}   ·   score {s:.2f}',loc='left',size=11)
        for tag,color,title in [('H',TEAL,'Hanford'),('L',GOLD,'Livingston')]:
            t = np.array([float(a['offset_ms']) for a in rows])
            y = np.array([float(a[tag]) for a in rows])
            dt = 0 if tag=='H' else float(rows[0]['lag_ms'])
            ax.plot(t,y,color=color,lw=1.3,label=title)
            ax.axvline(dt,color=color,lw=.85,ls='--')
            ax.scatter([dt],[y[np.argmin(abs(t-dt))]],color=color,s=32,zorder=3)
        ax.set_xlim(-110,110)
        ax.set_ylim(0,1.15*max(float(a[k]) for a in rows for k in ('H','L')))
        ax.set_xlabel('Time from the Hanford peak (ms)')
        ax.grid(axis='y',color=GRID)
        ax.legend(loc='upper right',fontsize=9,frameon=True,facecolor='white',edgecolor='none')
    axes[0].set_ylabel('Matched-filter magnitude')
    finish(fig,'trace')


if __name__ == '__main__':
    if '--extract' in sys.argv:
        extract()
    plot()
