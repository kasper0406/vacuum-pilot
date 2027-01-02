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
            sub = [t for t in trials if t['kind']==a['kind'] and float(t['level'])==float(a['level'])]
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

class Survey(unittest.TestCase):
    def test_survey_data(self):
        files = check_live(self,'survey')
        data = check_placements(self,'survey',files)
        self.assertTrue(all('score174' not in a for a in data))

    def test_counts(self):
        files = read(RESULT/'live.csv')
        live = sum(int(t['live']) for t in files)
        blocks = {int(a['file']):set(map(int,a['blocks'].split())) for a in files}
        counts = defaultdict(Counter)
        high = Counter()
        calibrated = Counter()
        cut = next(float(t['threshold']) for t in read(RESULT/'validation_rates.csv')
                   if t['mode']=='calibrated' and t['shapes']=='302')
        maxima = defaultdict(float)
        seen = set()
        last = None
        total = 0
        with gzip.open(RESULT/'passing.csv.gz','rt') as f:
            for a in csv.DictReader(f):
                g,t,k = int(a['file']),int(a['second']),int(a['shift'])
                q = float(a['score'])
                if g!=last:
                    self.assertNotIn(g,counts)
                    seen.clear()
                    last = g
                self.assertNotIn((t,k),seen)
                seen.add((t,k))
                self.assertGreater(q,s.FLOOR)
                self.assertIn((t-g)//64*64,blocks[g])
                self.assertIn((t-g)%64,range(2,62))
                self.assertLessEqual(abs(float(a['delay'])),5)
                self.assertIn(k,ORIGINAL)
                counts[g][k] += 1
                maxima[k] = max(maxima[k],q)
                high[k] += int(q>25)
                if q>cut:
                    calibrated[k] += 1
                total += 1
        tables = read(RESULT/'shifts.csv')
        self.assertEqual(len(tables),46)
        self.assertEqual(sum(int(a['n']) for a in tables),total)
        for t in tables:
            k = int(t['shift'])
            self.assertEqual(int(t['seconds']),live)
            self.assertEqual(int(t['n']),sum(c[k] for c in counts.values()))
            self.assertEqual(int(t['above25']),high[k])
            self.assertEqual(int(t['calibrated']),calibrated[k])
            self.assertEqual(float(t['maximum']),maxima[k])

    def test_details(self):
        rows = read(RESULT/'detail.csv.gz')
        calculated = s.soft.scores({k:np.array([float(a[k]) for a in rows]) for k in r.FIELDS})
        np.testing.assert_allclose(calculated,[float(a['score']) for a in rows])
        tables = read(RESULT/'shifts.csv')
        self.assertEqual(sum(a['shift']=='0' for a in rows),int(tables[0]['n']))
        self.assertTrue(all(int(a['shift'])==0 or float(a['score'])>25 for a in rows))
        for t in tables:
            group = [a for a in rows if a['shift']==t['shift'] and float(a['score'])>25]
            self.assertEqual(len(group),int(t['above25']))
            selected = [a for a in group if float(a['score'])==float(a['R'])
                        and float(a['forward'])>=1.5*float(a['reverse'])]
            self.assertEqual(len(selected),int(t['selected']))
            self.assertEqual(max((float(a['score']) for a in selected),default=0),float(t['selected_maximum']))

    def test_peaks(self):
        shifts = read(RESULT/'shifts.csv')
        diag = read(RESULT/'diagnostics.csv')
        replays = read(RESULT/'replays.csv')
        self.assertEqual(sum(a['sample']=='primary' for a in diag),10)
        for name,path,metric in [('primary','peaks.csv','maximum'),('direction','selected_peaks.csv','selected_maximum')]:
            if not (RESULT/path).exists():
                self.assertEqual(max(float(t[metric]) for t in shifts),0)
                continue
            for a in read(RESULT/path):
                group = [v for v in diag if v['sample']==name and v['group']==a['group'] and v['rank']==a['rank']]
                self.assertEqual(len(group),1)
                self.assertEqual(group[0]['score'],a['score'])
                if a['rank']=='1':
                    check = shifts[:1] if a['group']=='real' else shifts[1:]
                    self.assertEqual(float(a['score']),max(float(t[metric]) for t in check))
                if a['group']=='real':
                    n = sum(float(t[metric])>=float(a['score']) for t in shifts[1:])
                    self.assertAlmostEqual((1+n)/46,float(a['rank_fraction']))
                views = [v for v in replays if v['sample']==name and v['group']==a['group'] and v['rank']==a['rank']]
                self.assertIn(len(views),(19,38))
                self.assertEqual(len(views),int(group[0]['count']))
                self.assertEqual(sum(abs(float(t['offset_ms']))<=50 and float(t['score'])>s.FLOOR for t in views),
                                 int(group[0]['stable']))

    def test_limits(self):
        live = {a['file']:int(a['live']) for a in read(RESULT/'live.csv')}
        total = sum(live.values())
        n = int(read(RESULT/'shifts.csv')[0]['above25'])
        trials = read(RESULT/'trials.csv.gz')
        results = read(RESULT/'limits.csv')
        self.assertEqual(len(results),18)
        for a in results:
            sample = [t for t in trials if float(t['level'])==float(a['level']) and t['kind']==a['kind']]
            self.assertEqual(len(sample),4*len(live))
            good = [t for t in sample if float(t['pre302'])<=25<float(t['score302']) and abs(float(t['offset302']))<=.05]
            eps = sum(live[t['file']] for t in good)/(4*total)
            low = max(0.,eps-np.sqrt(np.log(20)*sum(q*q for q in live.values())/(8*total**2)))
            self.assertAlmostEqual(float(a['recovery']),eps)
            self.assertAlmostEqual(float(a['lower95']),low)
            self.assertEqual(int(a['count']),n)
            if low:
                self.assertAlmostEqual(float(a['upper90_day'])*low*total/86400,bound(n))
            else:
                self.assertTrue(np.isinf(float(a['upper90_day'])))



class Followup(unittest.TestCase):
    def test_tail(self):
        rows = read(RESULT/'tail.csv')
        source = [a for a in read(RESULT/'detail.csv.gz') if float(a['score'])>25]
        key = lambda a:(a['second'],a['shift'])
        index = {key(t):t for t in source}
        self.assertEqual(len(rows),len(index))
        for t in rows:
            a = index[key(t)]
            self.assertEqual(t['score'],a['score'])
            self.assertEqual(bool(int(t['selected'])),secondary(a))
            self.assertEqual(timing(a),(float(t['H']),float(t['L'])))
            self.assertEqual(bool(int(t['label'])),int(t['H1_n'])+int(t['L1_n'])>0)
        for t in read(RESULT/'label_counts.csv'):
            items = [q for q in rows if (not int(t['direction_required']) or int(q['selected']))
                     and (t['records']=='all' or (t['records']=='nearby')==bool(int(q['label'])))]
            counts = Counter(int(a['shift']) for a in items)
            self.assertEqual(counts[0],int(t['real']))
            self.assertAlmostEqual((len(items)-counts[0])/45,float(t['mean']))
            self.assertEqual(int(t['shifts_ge']),sum(counts[k]>=counts[0] for k in ORIGINAL[1:]))

    def test_unlisted(self):
        selected = [a for a in read(RESULT/'tail.csv') if a['selected']=='1' and a['label']=='0']
        real = [a for a in selected if a['shift']=='0']
        summary = read(RESULT/'unlisted.csv')
        self.assertEqual([a['H'] for a in real],[a['H'] for a in summary])
        for a,b in zip(real,summary):
            self.assertEqual(a['score'],b['score'])
            shifts = {t['shift'] for t in selected if t['shift']!='0' and float(t['score'])>=float(a['score'])}
            self.assertEqual(len(shifts),int(b['shifts_ge']))
            self.assertEqual(int(b['shifts']),45)

    def test_followup_replays(self):
        peaks = read(RESULT/'tail_real.csv')
        diag = read(RESULT/'tail_diagnostics.csv')
        replays = read(RESULT/'tail_replays.csv')
        self.assertEqual(len(peaks),len(diag))
        for a,b in zip(peaks,diag):
            self.assertEqual((a['rank'],a['score'],a['H']),(b['rank'],b['score'],b['H']))
            views = [t for t in replays if a['rank']==t['rank']]
            self.assertEqual(len(views),int(b['count']))
            self.assertEqual(int(b['stable']),sum(float(t['score'])>s.FLOOR and abs(float(t['offset_ms']))<=50
                                                 for t in views))

    def test_virgo(self):
        data = read(RESULT/'virgo.csv')
        groups = defaultdict(list)
        for a in read(RESULT/'virgo_controls.csv.gz'):
            groups[a['second']].append(a)
        real = read(RESULT/'tail_real.csv')
        self.assertEqual([a['H'] for a in data],[a['H'] for a in real])
        hashes = json.loads((RESULT/'virgo_hashes.json').read_text())
        self.assertEqual(set(hashes),{filename(int(a['file']),'V1') for a in data if a['status']!='unavailable'})
        for a in data:
            group = groups[a['second']]
            if a['status']!='checked':
                self.assertEqual(len(group),0)
                continue
            self.assertEqual(len(group),int(a['eligible']))
            self.assertEqual(len(group),len({t['epoch'] for t in group}))
            self.assertEqual([t['peak'] for t in group if t['epoch']==a['second']],[a['peak']])
            self.assertTrue(all(abs(float(t['offset_ms']))<=30 for t in group))
            ge = [t for t in group if float(t['peak'])>=float(a['peak'])]
            self.assertEqual(int(a['file_ge']),len(ge))
            self.assertAlmostEqual(len(ge)/len(group),float(a['fraction']))
            self.assertEqual(int(a['block_ge']),sum(int(t['epoch'])//64==int(a['second'])//64 for t in ge))

    def test_validation_timing(self):
        trials = read(RESULT/'validation_trials.csv.gz')
        for q in read(RESULT/'validation_rates.csv'):
            n,c = q['shapes'],float(q['threshold'])
            group = [a for a in trials if a['kind']=='long_clock' and float(a['level'])==2
                     and float(a['pre'+n])<=c<float(a['score'+n])]
            self.assertEqual(len(group),{'174':151,'302':811}[n])
            self.assertEqual(sum(abs(float(a['offset'+n]))<=.05 for a in group),{'174':97,'302':810}[n])


if __name__=='__main__':
    unittest.main()
