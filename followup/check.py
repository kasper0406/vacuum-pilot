"""Offline regression and accounting checks. Run with the saved products in results/."""
import csv
import json
import unittest
import numpy as np
from detector import F, FS, RATE, BAND, CUT, OUT, CAL, TEST, bank, classify, weights
from metrics import SEARCH, CANDIDATE, LOCK, LEVELS, read, threshold, digest
from confirm import FILES, CUTS, apply
from sphere import primary, E
from rosen import beam


def rows(name):
    with (OUT/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


def numeric(name):
    return np.genfromtxt(OUT/(name+'.csv'), delimiter=",",names=True)


class Filter(unittest.TestCase):
    def test_exact_time_and_power(self):
        templates = bank()
        w = np.broadcast_to(BAND.astype(float),(2,len(F)))
        x = templates[[4,43],None,:]*np.exp(-2j*np.pi*F*np.array([3.5,3.5-3/RATE])[:,None])
        x *= 12/np.sqrt((w*abs(x)**2).sum((1,2),keepdims=True))
        score = classify(x,w,templates,keep=(3,4))[0]
        for j,(key,index) in enumerate([('log',4),('bbh',13)]):
            self.assertEqual(score['index_'+key][j,0],index)
            self.assertEqual(score['t_'+key][j,0],.5)
            self.assertEqual(score['delay_'+key][j,0],-3/RATE)
            self.assertAlmostEqual(score['full_'+key][j,0],72,delta=1e-4)
            self.assertAlmostEqual(2*score['low_'+key][j,0]+score['high_'+key][j,0],144,delta=1e-4)
        x[:,:,CUT:] *= -1
        other = classify(x,w,templates,keep=(3,4))[0]
        for key in ('log','bbh'):
            for var in ('low_', 't_', 'delay_', 'index_'):
                np.testing.assert_array_equal(other[var+key],score[var+key])
            self.assertFalse(np.allclose(score['high_'+key],other['high_'+key]))

    def test_psd_stride(self):
        x = np.random.default_rng(42).standard_normal((2,64*FS))
        valid = np.ones(64,dtype=bool)
        valid[39:45]=False
        w = weights(x,valid)
        self.assertTrue(np.all(w[:,~BAND]==0))
        self.assertTrue(np.all(np.isfinite(w[:,BAND])&(w[:,BAND]>0)))
        self.assertIsNone(weights(x,~valid))
        x[:,39*FS:45*FS] *= 10000
        np.testing.assert_array_equal(w,weights(x,valid))
        x[:,49*FS:] *= 10000
        self.assertLess(float(np.median(weights(x,valid)[:,BAND]/w[:,BAND])),.94)


class Accounting(unittest.TestCase):
    def test_thresholds(self):
        lock = json.loads(LOCK.read_text())
        self.assertEqual(lock["source"],digest())
        self.assertEqual(len(set(CAL+TEST+list(FILES))),9)
        data, noise = read("cal","injections"), read("cal","noise")
        shift = noise['shift']!=0
        self.assertEqual(shift.sum(),lock["slide_seconds"])
        for method in SEARCH:
            t = threshold(noise[method][shift],6/3600)
            self.assertEqual(t,lock['time'][method])
            self.assertEqual(t,CUTS[method])
        bb = data['kind']=='binary'
        for method in CANDIDATE:
            for level in LEVELS:
                t = threshold(data[method][bb&(data["snr"]==level)],.05)
                self.assertEqual(t,lock['candidate'][method][str(level)])
        self.assertEqual(threshold(data["full_contrast"][bb],.05),CUTS['contrast'])
        gated = np.where(noise["full_contrast"][shift]>CUTS['contrast'],noise["full_log"][shift],-1)
        self.assertEqual(threshold(gated,6/3600),CUTS['power'])

    def tally(self,group):
        inj,noise = read(group,"injections"),read(group,"noise")
        for d in (inj,noise):
            self.assertEqual(set(d["file"]),set(TEST if group=="test" else FILES))
            self.assertTrue(np.all(d["block"]%64==0))
            self.assertTrue(np.all(d["gps"]//128==d["block"]//128))
            for key in SEARCH+CANDIDATE:
                self.assertTrue(np.isfinite(d[key]).all())
        zero = noise["shift"]==0
        self.assertEqual(len(set(noise['gps'][zero])),zero.sum())
        retained = {int(float(r['event_time'])) for r in rows(group+"_glitches") if int(r["retained"])}
        self.assertTrue(retained<=set(noise["gps"][zero]))
        rates = rows('confirm_rates') if group=="confirm" else [
            r for r in rows('rates') if r["group"]==group]+[
            dict(r,method="joint") for r in rows("joint_rates") if r['group']==group]
        flags = apply(noise)
        for r in rates:
            ix = {'zero':zero,'slides':~zero,'glitch':zero&np.isin(noise["gps"],list(retained))}[r['source']]
            hits = flags[r['method']][ix].sum()
            self.assertEqual(hits,int(r['hits']))
            self.assertEqual(ix.sum(),int(r['count']))
            self.assertAlmostEqual(hits/ix.sum()*(1 if r['source']=='glitch' else 3600),float(r['value']))
        events = read(group,"events")
        decisions = apply(events)
        actual = rows("confirm_mergers") if group=="confirm" else [
            r for r in rows("mergers") if r['group']==group]
        if group=="test":
            joint = {r["event"]:r["joint_pass"] for r in rows("joint_mergers")}
            for r in actual:
                r["joint_pass"]=joint[r["event"]]
        for j,r in enumerate(actual):
            self.assertEqual(events['event'][j],r["event"])
            for method in decisions:
                self.assertEqual(int(r[method+"_pass"]),int(decisions[method][j]))
        if group=="confirm":
            self.assertFalse(np.any(flags['search']&flags['joint']&~zero))
        passing = set(noise['gps'][zero&(flags['joint']|flags['search'])])&retained
        self.assertEqual(passing,{1246488647} if group=="test" else {1248243412,1253753329})
        for gps in passing:
            d=np.loadtxt(OUT/f"tile_{int(gps)}.csv",delimiter=',')
            self.assertTrue(np.isfinite(d).all())
            np.testing.assert_allclose(d[[1,-1],0],[32,400])
        trials = rows('confirm_trials') if group=="confirm" else [
            r for r in rows('sensitivity')+rows("candidate") if r["group"]==group]+[
            dict(r,method="joint") for r in rows("joint_trials") if r['group']==group]
        flags = apply(inj)
        for r in trials:
            m=r['method']
            ix = (inj['snr']==int(r['snr']))&(inj['kind']==r['kind'])
            values = flags[m] if m in flags else (inj[m]>float(r['threshold']))
            self.assertEqual(values[ix].sum(),int(r['hits']))
            self.assertEqual(ix.sum(),int(r['count']))
            self.assertAlmostEqual(values[ix].mean(),float(r['value']))
        gaps = rows("confirm_family_gap_pp") if group=='confirm' else [
            r for r in rows('family_gap_pp') if r['group']==group]
        for r in gaps:
            x = flags[r['method']].astype(int)
            level = inj['snr']==int(r['snr'])
            l = level&(inj['kind']=='log')
            b = level&(inj['kind']=='binary')
            np.testing.assert_array_equal(inj['gps'][l],inj['gps'][b])
            self.assertAlmostEqual(100*(x[l]-x[b]).mean(),float(r['value']))

    def test_scores(self):
        self.tally('test')

    def test_confirmation(self):
        self.tally('confirm')


class Gravity(unittest.TestCase):
    def test_flat_core(self):
        s=primary(0.,tol=1e-12)
        np.testing.assert_allclose([s['c'],s['kappa'],s['R'],s['l']],[-2,1,2,.5],atol=1e-9,rtol=0)

    def test_geometry(self):
        data=numeric('horizons')
        self.assertLess(max(data['max_constraint']),2e-11)
        self.assertLess(max(numeric("primary_refinement")['constraint']),2e-11)
        for name,value in [('matched',1),('asymmetric',.007)]:
            group=data[data['target']==value]
            np.testing.assert_allclose(group['ratio'],value,rtol=2e-5)
            self.assertLess(abs(group['Y'][-1]-group['Y'][2]),1e-7)
            trace=numeric(name)
            self.assertTrue(np.all((trace['P']>0)&(trace['P']<1)&(trace['q']>0)))
            self.assertTrue(np.all(np.diff(trace['y'])>=0))
            ray=numeric(name+'_radial')
            self.assertTrue(np.all(np.diff(ray['y'])>0))
            self.assertTrue(np.all(ray['distance_to_C']>0))
            np.testing.assert_allclose(ray['distance_to_C']+ray['y'],trace['y'][-1],atol=1e-10,rtol=0)

    def test_turn(self):
        r=numeric('ray')
        self.assertTrue(np.all(np.diff(r["s"])>0))
        self.assertEqual(np.argmin(r["rescaled_radius"]),np.argmin(r["y"]))
        self.assertLess(abs(r['z'][-1]-2*(E+.005)),2e-8)
        self.assertAlmostEqual(np.degrees(np.ptp(r['phi'])),374.75,delta=.1)

    def test_plane(self):
        trace,stats=beam(32)
        d=numeric('beam32')
        np.testing.assert_allclose(trace[::4],np.column_stack([d[k] for k in d.dtype.names]),atol=1e-8)
        c=numeric('beam_convergence')
        self.assertTrue(np.all(np.diff(c['max_width_error'])<0))
        self.assertLess(max(c['width_check']),3e-11)
        self.assertLess(max(c['rate_check']),1e-10)
        self.assertGreater(min(c["max_rate_error"]),1.2)


if __name__=="__main__":
    unittest.main()
