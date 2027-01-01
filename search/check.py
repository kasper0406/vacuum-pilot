"""Offline checks for the live-time, background, geometry, sensitivity and bound."""
import json
import unittest
from collections import Counter
import numpy as np
from survey import (d,r,OUT,SHIFTS,DATES,FLOOR,HIGH,EXCLUDED,HASHES,read,
                    recenter,shortlist,score)
from analysis import bound,shape,exposure
from radiation import rss2,polarizations,raw,antenna,COUNT,KINDS,LEVELS
from challenge import banks,thresholds


class Method(unittest.TestCase):
    def test_slide_bijections(self):
        self.assertEqual(len(set(SHIFTS)),46)
        for k in SHIFTS:
            self.assertEqual(set((np.arange(60)+k)%60),set(range(60)))
            if k:
                self.assertGreaterEqual(min(k,60-k),8)

    def test_fft_and_hrss(self):
        y,lost = polarizations(1.7,5,.9,-.6)
        np.testing.assert_allclose(rss2(y),1.,atol=2e-14)
        time = np.fft.irfft(y)*d.FS
        np.testing.assert_allclose(np.sum(time*time,axis=(1,2))/d.FS,1.,atol=2e-14)
        self.assertTrue(np.all((lost>=-1e-12)&(lost<.01)))
        z = raw(1.7,5,.9,-.6)
        np.testing.assert_allclose(z[3,:,:len(d.F)],-z[1,:,:len(d.F)]*(d.F/100)**2)

    def test_sky(self):
        for ra in np.arange(0,6,.1):
            resp,lag = antenna(1241900000.1,ra,.1,1.3)
            other,_ = antenna(1241900000.1,ra,.1,1.3+np.pi/2)
            np.testing.assert_allclose(resp,-other,atol=1.e-12)
            self.assertLessEqual(np.max((resp**2).sum(1)),1.00001)
            self.assertLess(abs(lag),.0101)

    def test_screen(self):
        rng = np.random.default_rng(42)
        buf = (rng.normal(size=(15,2,len(d.F)))+1j*rng.normal(size=(15,2,len(d.F))))*.75
        w = np.tile(d.BAND.astype(float),(2,1))
        for b in banks():
            # Explicit wrap-around and extreme lag, a subsecond boundary and a fresh shape.
            x = buf.copy()
            y = b[2][-1]
            for det,j,t in [(0,14,5.998),(1,2,2.998+5/512)]:
                x[j,det] += 18*y*np.exp(-2j*np.pi*d.F*t)/np.linalg.norm(y[d.BAND])
            hh,ll,sh = shortlist(x,w,b)
            choices = set(zip(hh,ll))
            self.assertIn((59,8),choices)
            self.assertTrue(np.all((hh+sh)%60==ll))
            # Compare to brute force on every second of three entire searches.
            for off in [0,9,52]:
                h = np.arange(60)
                l = (h+off)%60
                data = recenter(x,h,l)
                for k in range(0,60,15):
                    z,q = score(data[k:k+15],w,b)
                    self.assertTrue(np.all(q<=z[:,r.INDEX['R']]))
                    for j in np.flatnonzero(z[:,r.INDEX['R']]>FLOOR):
                        self.assertIn((h[k+j],l[k+j]),choices)

    def test_bound(self):
        self.assertAlmostEqual(bound(0),np.log(20))
        self.assertAlmostEqual(bound(1),4.7438645184)

    def test_matching_with_ties(self):
        def fake(scores):
            return [dict(shift=9,score=s) for s in scores]
        n,c = thresholds([fake([21,20,20,20,18]),fake([25,24,23,20,19])],1.)
        self.assertEqual(n,1)
        self.assertEqual(c,[20,24])


class Accounting(unittest.TestCase):
    def test_selection(self):
        self.assertEqual(len(set(DATES)),24)
        self.assertTrue(EXCLUDED.isdisjoint(DATES))
        self.assertEqual(set(json.loads(HASHES.read_text())),{r.filename(g,site) for g in DATES for site in r.IFOS})
        for row in read(OUT/'live.csv'):
            ids = set(map(int,row['blocks'].split()))
            self.assertEqual(int(row['live']),60*len(ids))
            self.assertTrue(ids.issubset(range(0,4096,64)))

    def test_background(self):
        live = {int(a['file']):set(map(int,a['blocks'].split())) for a in read(OUT/'live.csv')}
        data = read(OUT/'noise.csv.gz')
        self.assertEqual(len(data),len(set((t['second'],t['shift']) for t in data)))
        for t in data:
            g,i,h,l,k = map(int,(t['file'],t['block'],t['second'],t['other'],t['shift']))
            self.assertIn(i,live[g])
            self.assertIn(h-g-i-2,range(60))
            self.assertEqual((h-g-i-2+k)%60,l-g-i-2)
            self.assertGreater(float(t['score']),FLOOR)
            shape(int(float(t['shape'])))
        from soft import scores
        computed = scores({k:np.array([float(t[k]) for t in data]) for k in r.FIELDS})
        np.testing.assert_allclose(computed,[float(t['score']) for t in data])
        for a in read(OUT/'shifts.csv'):
            group = [float(t['score']) for t in data if t['shift']==a['shift']]
            self.assertEqual(len(group),int(a['n']))
            self.assertEqual(max(group),float(a['maximum']))
            self.assertEqual(sum(q>HIGH for q in group),int(a['high']))

    def test_injections_and_limits(self):
        live = exposure()
        data = read(OUT/'injections.csv.gz')
        self.assertEqual(len(data),len(live)*COUNT*len(KINDS)*len(LEVELS))
        draws = {}
        for a in data:
            key = a['file'],a['trial']
            params = tuple(a[k] for k in ('second','p','a','cosi','ra','dec','epoch','phase','psi'))
            self.assertEqual(draws.setdefault(key,params),params)
            self.assertEqual(int(a['found']),int(not int(a['pre']) and float(a['score'])>HIGH and abs(float(a['error']))<=.05))
        self.assertEqual(len(draws),len(live)*COUNT)
        for a in read(OUT/'limits.csv'):
            matches = [t for t in data if (t['kind'],t['hrss22'])==(a['kind'],a['hrss22'])]
            weighted = sum(int(t['found'])*live[int(t['file'])] for t in matches)/(sum(live.values())*COUNT)
            self.assertAlmostEqual(weighted,float(a['efficiency']))
            low = float(a['lower95'])
            self.assertLessEqual(low,weighted)
            if low:
                self.assertAlmostEqual(float(a['upper90_day'])*sum(live.values())*low/86400,bound(int(a['real_high'])))
            else:
                self.assertTrue(np.isinf(float(a['upper90_day'])))

    def test_replays(self):
        stable = read(OUT/'stability.csv')
        self.assertEqual(Counter(a['group'] for a in stable),{'real':5,'shift':5})
        for a in stable:
            self.assertIn(int(a['replays']),(19,38))
            self.assertLessEqual(int(a['same']),int(a['passed']))
            self.assertGreaterEqual(int(a['same']),1)

    def test_challenge(self):
        results = read(OUT/'challenge.csv')
        self.assertEqual(len(results),len(KINDS)*len(LEVELS)+2)
        for a in results:
            self.assertEqual(int(a['gains'])-int(a['losses']),int(a['extra_count'])-int(a['base_count']))
        for file,cut in [('noise','base_cut'),('shifted','extra_cut')]:
            data = read(OUT/f'{file}.csv.gz')
            if file=='shifted':
                self.assertTrue(all(int(a['shift']) in SHIFTS[1:] for a in data))
            self.assertEqual(sum(int(a['shift'])!=0 and float(a['score'])>float(results[0][cut])
                                 for a in data),int(results[0]['shift_count']))


if __name__ == '__main__':
    unittest.main()
