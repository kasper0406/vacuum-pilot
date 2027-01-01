"""Offline cross-checks of the archived study and statistical summaries."""
from collections import Counter,defaultdict
import csv
import gzip
import json
import sys
import unittest
import numpy as np
from sample import manifest,excluded,START,END,RESULT,filename,SITES,BROAD
from engine import VIEWS,ORIGINAL,SAMPLES
from forward import s,r,d,read,bound
from validate_bank import thresholds,accepted
from summarize_survey import secondary,summary_shape
from long_search import GRID,EXTRA
from tables import timing


def check_live(case,stage):
    pairs = manifest()[stage]
    key = 'validation_' if stage=='validation' else ''
    files = read(RESULT/(key+'live.csv'))
    case.assertEqual([int(a['file']) for a in files],[g for g,n in pairs])
    hashes = json.loads((RESULT/(stage+'_hashes.json')).read_text())
    case.assertEqual(set(hashes),{filename(g,k) for k in SITES for g,n in pairs})
    case.assertTrue(all(len(h)==64 and int(h,16)>0 for h in hashes.values()))
    for t,(g,n) in zip(files,pairs):
        blocks = set(map(int,t['blocks'].split()))
        case.assertLessEqual(len(blocks),n)
        case.assertTrue(blocks.issubset(range(0,4096,64)))
        case.assertEqual(int(t['live']),60*len(blocks))
        case.assertLessEqual(len(blocks)*64,int(t['valid']))
        case.assertLessEqual(int(t['valid']),int(t['mask_seconds']))
    return files


def check_placements(case,stage,files):
    key = 'validation_' if stage=='validation' else ''
    pars = read(RESULT/(key+'placements.csv'))
    count = SAMPLES[stage]
    blocks = {int(v['file']):set(map(int,v['blocks'].split())) for v in files}
    case.assertEqual(len(pars),len(blocks)*count)
    case.assertEqual({(int(t['file']),int(t['trial'])) for t in pars},
                     {(g,j) for g in blocks for j in range(count)})
    for a in pars:
        g,t = int(a['file']),int(a['second'])
        case.assertIn((t-g)//64*64,blocks[g])
        case.assertIn((t-g)%64,range(2,62))
        case.assertTrue(0<=float(a['epoch'])<1)
        case.assertIn(int(a['profile']),range(3,7))
    data = read(RESULT/(key+'trials.csv.gz'))
    case.assertEqual(len(data),len(pars)*(24 if stage=='validation' else 18))
    case.assertEqual(len(data),len({(t['file'],t['trial'],t['kind'],t['level']) for t in data}))
    case.assertEqual(Counter((a['file'],a['trial']) for a in data),
                     {(a['file'],a['trial']):24 if stage=='validation' else 18 for a in pars})
    return data


class Design(unittest.TestCase):
    def test_disjoint(self):
        plan = manifest()
        first = [g for g,n in plan['validation']]
        second = [g for g,n in plan['survey']]
        self.assertEqual(len(first),36)
        self.assertEqual(len(second),1592)
        self.assertEqual(len(set(first+second)),len(first+second))
        self.assertTrue(excluded().isdisjoint(first+second))
        self.assertEqual(Counter(6*(t-START)//(END-START) for t in first),{j:6 for j in range(6)})
        for stage in plan.values():
            self.assertTrue(all(g%4096==0 and START<=g<=END-4096 and 44<=n<=64 for g,n in stage))

    def test_fixed_shapes(self):
        small,large = (VIEWS[k]() for k in (174,302))
        for k,b in ((174,small),(302,large)):
            self.assertEqual(len(b[0])+len(b[2]),k)
            self.assertEqual(len(b[3])+len(b[4]),390)
        for k in range(5):
            np.testing.assert_array_equal(small[k],large[k][:len(small[k])])
        self.assertEqual(EXTRA+len(GRID),sum(len(b) for b in large[:3]))
        for i in [*range(30),*range(66,338)]:
            k,p,a,beta = summary_shape(dict(shape=i))
            self.assertGreaterEqual(p,1)
            self.assertGreater(a,0)
        np.testing.assert_array_equal(ORIGINAL,np.r_[0,8:53])

    def test_diagnostic(self):
        self.assertFalse(secondary(dict(score=25)))
        self.assertFalse(secondary(dict(score=26,R=52)))
        self.assertTrue(secondary(dict(score=26,R=26,forward=30,reverse=20)))
        self.assertFalse(secondary(dict(score=26,R=26,forward=30,reverse=20.1)))

    def test_tied_cut(self):
        bg = [dict(shapes=k,score=v) for k in (174,302) for v in (30,25,24,24,20)]
        c = thresholds(bg,3.)['matched']
        self.assertTrue(all(24<t<25 for t in c.values()))

    def test_preexisting(self):
        a = dict(kind='long_clock',score302=26,pre302=25,offset302=-.05)
        self.assertTrue(accepted(a,302,25))
        self.assertFalse(accepted(dict(a,pre302=25.001),302,25))
        self.assertFalse(accepted(dict(a,offset302=.051),302,25))
        self.assertFalse(accepted(dict(a,score302=25),302,25))


class Validation(unittest.TestCase):
    def test_sample(self):
        files = check_live(self,'validation')
        check_placements(self,'validation',files)

    def test_calibration(self):
        files = read(RESULT/'validation_live.csv')
        hours = 45*sum(int(t['live']) for t in files)/3600
        bg = read(RESULT/'validation_noise.csv.gz')
        self.assertTrue(all(int(a['shift']) in ORIGINAL[1:] for a in bg))
        self.assertEqual(len(bg),len({(a['shapes'],a['shift'],a['second']) for a in bg}))
        fixed = {a['shapes']:a['cut'] for a in read(BROAD/'results/long_rates.csv')}
        matched = []
        for a in read(RESULT/'validation_rates.csv'):
            self.assertAlmostEqual(float(a['hours']),hours)
            n = sum(q['shapes']==a['shapes'] and float(q['score'])>float(a['threshold']) for q in bg)
            self.assertEqual(int(a['n']),n)
            self.assertAlmostEqual(float(a['per_hour']),n/hours)
            if a['mode']=='calibrated':
                self.assertEqual(a['threshold'],fixed[a['shapes']])
            else:
                matched.append(n)
        self.assertEqual(len(matched),2)
        self.assertEqual(*matched)

    def test_pairing(self):
        trials = read(RESULT/'validation_trials.csv.gz')
        rates = read(RESULT/'validation_rates.csv')
        c = {(a['mode'],a['shapes']):float(a['threshold']) for a in rates}
        paired = read(RESULT/'validation_pairs.csv')
        self.assertEqual(len(paired),48)
        for a in paired:
            sub = [t for t in trials if t['kind']==a['kind'] and t['level']==a['level']]
            self.assertEqual(len(sub),864)
            for k in ('174','302'):
                threshold = c[a['mode'],k]
                n = sum(float(t['score'+k])>threshold and (a['kind'].startswith('binary_') or
                     (abs(float(t['offset'+k]))<=.05 and float(t['pre'+k])<=threshold)) for t in sub)
                self.assertEqual(int(a['bank'+k]),n)
            diff = int(a['bank302'])-int(a['bank174'])
            self.assertEqual(diff,int(a['gained'])-int(a['lost']))
            self.assertAlmostEqual(diff/864,float(a['change']))

    def test_gate(self):
        rates = read(RESULT/'validation_rates.csv')
        v = json.loads((RESULT/'decision.json').read_text())
        fixed = {a['shapes']:int(a['n']) for a in rates if a['mode']=='calibrated'}
        criteria = [fixed['302']<2*fixed['174']]
        for mode in ('calibrated','matched'):
            rows = [a for a in read(RESULT/'validation_pairs.csv') if a['mode']==mode]
            binary = [t for t in rows if t['kind'].startswith('binary_')]
            criteria.append(sum(int(t['bank302']) for t in binary)<.05*sum(int(t['n']) for t in binary))
            for a in rows:
                if a['kind']=='long_clock':
                    criteria.append(float(a['change'])>=.25 and float(a['low'])>0)
                    if float(a['level'])==2:
                        criteria.append(int(a['bank302'])>=.70*int(a['n']))
                elif float(a['level'])==2 and a['kind']!='pulsed':
                    criteria.append(float(a['change'])>=-.05)
        self.assertEqual(len(criteria),len(v['criteria']))
        self.assertEqual(v['pass'],all(criteria))
        self.assertEqual(v['pass'],all(v['criteria'].values()))
if __name__=='__main__': unittest.main()
