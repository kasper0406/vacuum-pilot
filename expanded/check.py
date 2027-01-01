"""Regression tests. Test suite uses archived trial scores and synthetic data."""
import csv
import gzip
import json
import unittest
import numpy as np
from scoring import d,templates,parameters,hashes,LOCK,OUT,OLD,read,rank,cut,full,noise,extra,METHODS
from evaluate import decisions,bootstrap_weights
from fresh import FRESH
from transfer import phase


def rows(name):
    with (OUT/name).open() as f:
        return list(csv.DictReader(f))


class Filters(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.banks=templates()

    def test_grid(self):
        params=sum(parameters(),[])
        self.assertEqual(len(set(params)),390)
        np.testing.assert_array_equal(np.concatenate(self.banks[:2]),d.bank())
        self.assertEqual((min(r[0] for r in params),max(r[0] for r in params)),(32,260))

    def test_pipeline(self):
        # Direct 4-tile baseline compared with the faster full-band code,
        # including a nonzero Livingston slide.
        rng=np.random.default_rng(374)
        w=np.broadcast_to(d.BAND.astype(float),(2,len(d.F)))
        x=(rng.normal(size=(4,2,len(d.F)))+1j*rng.normal(size=(4,2,len(d.F))))
        template=self.banks[2][20]
        for j in range(4):
            tone=template*np.exp(-2j*np.pi*d.F*(j+2.5))
            x[j]+=18*tone/np.sqrt((w*abs(tone)**2).sum())
        a=noise(x,w,self.banks,np.ones(4,dtype=bool))
        b=d.classify(x,w,d.bank(),(0,2))
        for offset in (0,2):
            for i in range(4):
                sel=(a[:,0]==i)&(a[:,1]==(i+offset)%4)
                # The toy buffer count of four aliases some offsets.
                data=a[sel][:4]
                np.testing.assert_allclose(data[:,3],b[offset]['full_log'][i],rtol=3e-6)
                np.testing.assert_allclose(data[:,5],b[offset]['full_bbh'][i],rtol=3e-6)
        for j in range(4):
            entry=a[(a[:,0]==j)&(a[:,1]==j)&(a[:,2]==j)][0]
            self.assertGreater(entry[3],10)
            # Directly sample the original FFT in tile j. No time translation.
            shapes=np.concatenate(self.banks[2:])
            _,z,norm=d.matched(x[j:j+1],w,shapes,(j+2,j+3))
            power=abs(z[0])**2/norm[1,:,:,None]
            from scipy.ndimage import maximum_filter1d
            score=np.minimum(power[0],maximum_filter1d(power[1],11,axis=-1))[:,5:-5]
            self.assertAlmostEqual(entry[7],score.max(),delta=2e-4)
            self.assertEqual(entry[9],30+score.max(axis=1).argmax())

    def test_known_signal(self):
        h=self.banks[3][58]
        w=np.broadcast_to(d.BAND.astype(float),(2,len(d.F)))
        x=h*np.exp(-2j*np.pi*d.F*np.array([3.5,3.5-3/512])[:,None])
        x*=12/np.sqrt((w*abs(x)**2).sum())
        ans=full(x[None],w,self.banks)[0]
        self.assertAlmostEqual(ans[4],72,delta=1e-4)
        self.assertAlmostEqual(ans[5],144,delta=1e-4)
        self.assertEqual(ans[6],136)


class Results(unittest.TestCase):
    def test_lock(self):
        lock=json.loads(LOCK.read_text())
        self.assertEqual(lock['hashes'],hashes())
        q=read('cal_noise.csv.gz')
        shifts=q['shift']!=0
        self.assertEqual(shifts.sum(),72500)
        for k,r in rank(q).items():
            self.assertEqual(lock['floors'][k],cut(r[shifts]))
            self.assertEqual((r[shifts]>lock['floors'][k]).sum(),120)
        with gzip.open(OLD/'results/cal_noise.csv.gz','rt') as f:
            original=list(csv.DictReader(f))
        for j,k in [('gps','gps'),('shift','shift'),('log','full_log'),('old','full_bbh')]:
            np.testing.assert_allclose(q[j],[float(r[k]) for r in original],atol=2e-5,rtol=1e-6)

    def test_development(self):
        t=read("target.csv")
        with (OLD/'results/test_events.csv').open() as f:
            e=next(row for row in csv.DictReader(f) if row['event']==t['name'][0])
        np.testing.assert_allclose([t['log'][0],t['old'][0]],[float(e['full_log']),float(e['full_bbh'])],rtol=2e-6)
        self.assertEqual(t['win'][0],136)
        hit=decisions(t,json.loads(LOCK.read_text())['floors'])
        self.assertEqual([bool(h[0]) for h in hit.values()],[True,False,False,False])

    def test_bootstrap(self):
        w,f=bootstrap_weights()
        self.assertEqual(w.shape,(462,6))
        self.assertTrue((w.sum(1)==6).all())
        self.assertEqual(f.sum(),46656)

    def test_fresh(self):
        x=read('test_injections.csv.gz')
        y=read('test_noise.csv.gz')
        self.assertEqual(set(x['file']),set(FRESH))
        self.assertEqual(set(y['file']),set(FRESH))
        self.assertEqual(len(np.unique(y['gps'][y['shift']==0])),(y['shift']==0).sum())
        np.testing.assert_array_equal(x['gps'][x['kind']=='log'],x['gps'][x['kind']=='heavy'])
        np.testing.assert_array_equal(x['gps'][x['kind']=='binary'],x['gps'][x['kind']=='uniform'])
        self.assertTrue((x['expanded']>=x['mass_score']).all())
        for data in [x,y]:
            for field in ('log','old','new_net','expanded'):
                self.assertTrue(np.isfinite(data[field]).all())
        for mode in ('fixed','matched'):
            floors={r['method']:float(r['floor']) for r in rows('rates.csv') if r['mode']==mode}
            if mode=='fixed':
                self.assertEqual(floors,json.loads(LOCK.read_text())['floors'])
            bhit=decisions(y,floors)
            for m in METHODS:
                flags=bhit[m][y['shift']!=0]
                r=next(r for r in rows('rates.csv') if r['method']==m and r['mode']==mode and r['source']=='slides')
                self.assertEqual(flags.sum(),int(r['hits']))
                if mode=='matched':
                    self.assertEqual(flags.sum(),len(flags)//600)
            hit=decisions(x,floors)
            for r in rows('trials.csv'):
                if r['mode']!=mode:continue
                q=x['kind']==r['kind']
                if int(r['snr']):q&=x['snr']==int(r['snr'])
                a,b=hit[r['method']][q],hit['base'][q]
                self.assertEqual(len(a),int(r['count']))
                self.assertEqual(a.sum(),int(r['hits']))
                self.assertEqual((b&~a).sum(),int(r['lost']))
                self.assertEqual((a&~b).sum(),int(r['gained']))

    def test_clocks(self):
        for name in ('matched','asymmetric'):
            data=np.genfromtxt(OUT/f'clock_{name}_256.csv',delimiter=',',names=True)
            self.assertTrue((np.diff(data['remaining_receiver'])<0).all())
            self.assertAlmostEqual(data['normalized_gain'][-1],1.,delta=1e-7)
            # Local finite differences from independently integrated arrival times.
            i=np.flatnonzero(data['s']==4)[0]
            tau=data['remaining_receiver']
            f=(data['s'][i+1]-data['s'][i-1])/(tau[i-1]-tau[i+1])
            self.assertAlmostEqual(f*tau[i]/data['log_phase_gain'][i],1,delta=.002)
            for a in (2.,12.):
                x,y,meta=phase(name,a)
                self.assertTrue(.02<meta['duration']<.4)
                self.assertTrue(1.5<meta['a']<10)
                self.assertLess(np.linalg.norm(x-phase(name,a,128)[0])/np.linalg.norm(x),1e-6)
        r=read('timing_trials.csv.gz')
        for j,t in enumerate(rows('timing_recovery.csv')):
            sel=r['wave']==j
            self.assertEqual(sel.sum(),int(t['n']))
            for m in METHODS:
                self.assertEqual(r[m+'_pass'][sel].sum(),int(t[m]))


if __name__=='__main__':
    unittest.main()
