"""Offline cross-checks of numerical signals, coincidences and exposure accounting."""
import json
from collections import Counter
import unittest
import numpy as np
from inputs import HERE,RESULT,START,END,filename,SITES
from run_search import SAMPLE,N
from forward import s,r,d,rad,banks,KINDS,STRENGTH,CUT,models,read,FS
from transients import pair,cluster,NS,WINDOW,follow_dates
from direction import direction,AMP
from tables import decoded,bound


class Methods(unittest.TestCase):
    def test_strain_and_time_direction(self):
        for profile in range(3,7):
            args = (profile,4.,7.,.3,.5,34.,360.,.32,-.1,3.8,.7)
            h,duration = models(*args)
            self.assertTrue(.01<duration<.4)
            np.testing.assert_allclose(rad.rss2(h),1.,rtol=1.e-12)
            y = np.fft.irfft(h)*d.FS
            np.testing.assert_allclose(np.sum(y*y,axis=(1,2))/d.FS,1.,atol=1.e-11)
            for a,b in [(0,3),(1,4)]:
                np.testing.assert_allclose(abs(h[a]),abs(h[b]),atol=1.e-13)
            fine,_ = models(*args,fs=16384)
            # q[::-1] maps t to -t-(n+1)/fs for n samples ending at -1/fs.
            # Undo the known difference in reversal origins before comparing.
            dt = (int(FS*duration)+1)/FS-(int(2*FS*duration)+1)/(2*FS)
            fine[3:] *= np.exp(2j*np.pi*d.F*dt)
            self.assertLess(np.linalg.norm(h-fine,axis=(1,2)).max(),1.e-7)

    def test_reverse_filter(self):
        b = banks()[1]
        z = b[2][48]
        offset = np.exp(-2j*np.pi*d.F*3.5)
        buf = np.stack([np.tile(z*offset,(2,1)),np.tile(z.conj()*offset,(2,1))])
        w = np.tile(d.BAND.astype(float),(2,1))
        f,v = direction(buf,w,b)
        self.assertGreater(f[0],v[0])
        self.assertGreater(v[1],f[1])
        np.testing.assert_allclose(f,v[::-1],rtol=.00002)

    def test_template_index(self):
        b = banks()[1]
        self.assertEqual(len(b[0])+len(b[2]),174)
        self.assertEqual(len(b[3])+len(b[4]),390)
        for k in range(66,138):
            self.assertEqual(decoded(k)[1:],decoded(k+72)[1:])

    def test_catalog_clock(self):
        def event(ns,f=80.):
            return dict(ns=ns,snr=10.,freq=f,id=str(ns))
        h = event(2*NS)
        self.assertEqual(pair(h,event(2*NS+WINDOW,160),0)['shift'],0)
        self.assertIsNone(pair(h,event(2*NS+WINDOW+1),0))
        self.assertIsNone(pair(h,event(2*NS,160.01),0))
        self.assertIsNone(pair(h,event(62*NS-1),0))
        self.assertIsNone(pair(h,event(7*NS),0))
        for t in s.SHIFTS:
            self.assertEqual(pair(h,event((2+int(t))*NS),0)['shift'],t)
        self.assertEqual(len(cluster([event(0),event(1),event(NS//10),event(NS//10+1)])),2)

    def test_catalog_equivalence(self):
        rng = np.random.default_rng(42)
        for i in range(1000):
            a,b = map(int,rng.integers(0,60*NS,size=2))
            expected = [k for k in s.SHIFTS if abs(a-(b-int(k)*NS)%(60*NS))<=WINDOW]
            got = pair(dict(ns=a+2*NS,snr=9.,freq=80.),dict(ns=b+2*NS,snr=8.,freq=90.),0)
            self.assertEqual(expected,[] if got is None else [got['shift']])

    def test_fixed_sample(self):
        self.assertEqual(len(SAMPLE),48)
        self.assertEqual(len(set(SAMPLE)),48)
        self.assertTrue(set(SAMPLE).isdisjoint(s.DATES))
        days = np.linspace(START,END,7)
        for a,b in zip(days,days[1:]):
            self.assertEqual(sum(a<=g<b for g in SAMPLE),8)
        self.assertTrue(all(g%4096==0 and START<=g<=END-4096 for g in SAMPLE))
        self.assertEqual(CUT,25.)
        self.assertEqual(len(s.SHIFTS),46)

    def test_pilot(self):
        for row in read(RESULT/'pilot.csv'):
            self.assertEqual(int(row['n']),288)
            if row['kind'] in KINDS[:2] and float(row['hrss22'])==2.:
                self.assertGreater(int(row['timed']),144)


class Accounting(unittest.TestCase):
    def test_trigger_screen(self):
        hits = read(RESULT/'catalog_pairs.csv.gz')
        shifts = read(RESULT/'catalog_shifts.csv')
        self.assertEqual(set(int(a['shift']) for a in shifts),set(s.SHIFTS))
        for a in shifts:
            group = [t for t in hits if t['shift']==a['shift']]
            self.assertEqual(len(group),int(a['hits']))
            self.assertEqual(max([float(t['score']) for t in group],default=0),float(a['maximum']))
        for a in hits:
            self.assertLessEqual(abs(float(a['lag_ms'])),50)
            self.assertEqual(float(a['score']),min(float(a['H_snr']),float(a['L_snr'])))
            self.assertTrue(.5<=float(a['H_freq'])/float(a['L_freq'])<=2)
        self.assertEqual([a for a in hits if a['shift']=='0'],read(RESULT/'catalog_real.csv'))
        self.assertEqual(len(read(RESULT/'catalog_followup.csv')),min(8,int(shifts[0]['hits'])))
        self.assertEqual(sum(int(a['mask_seconds']) for a in read(RESULT/'catalog_days.csv')),int(shifts[0]['mask_seconds']))

    def test_files(self):
        for key,dates in [('strain',SAMPLE),('follow_strain',follow_dates())]:
            files = json.loads((HERE/(key+'.json')).read_text())
            self.assertEqual(set(files),{filename(g,k) for k in SITES for g in dates})
            self.assertTrue(all(len(v)==64 for v in files.values()))
        records = read(RESULT/'live.csv')
        self.assertEqual([int(a['file']) for a in records],SAMPLE)
        for a in records:
            b = set(map(int,a['blocks'].split()))
            self.assertTrue(b.issubset(range(0,4096,64)))
            self.assertEqual(int(a['live']),60*len(b))
            self.assertLessEqual(64*len(b),int(a['valid']))
            self.assertLessEqual(int(a['valid']),int(a['mask_seconds']))

    def test_background(self):
        data = read(RESULT/'passing.csv.gz')
        blocks = {int(a['file']):set(map(int,a['blocks'].split())) for a in read(RESULT/'live.csv')}
        self.assertEqual(len(data),len(set((a['second'],a['shift']) for a in data)))
        for a in data:
            g,i,h,l,k = [int(a[key]) for key in ('file','block','second','other','shift')]
            self.assertIn(i,blocks[g])
            self.assertIn(k,s.SHIFTS)
            self.assertIn(h-g-i-2,range(60))
            self.assertEqual((h-g-i-2+k)%60,l-g-i-2)
            self.assertGreater(float(a['score']),s.FLOOR)
            decoded(int(float(a['shape'])))
        computed = s.soft.scores({k:np.array([float(t[k]) for t in data]) for k in r.FIELDS})
        np.testing.assert_allclose(computed,[float(t['score']) for t in data])
        for a in read(RESULT/'shifts.csv'):
            group = [float(t['score']) for t in data if t['shift']==a['shift']]
            self.assertEqual(len(group),int(a['n']))
            self.assertEqual(sum(t>CUT for t in group),int(a['high']))
            self.assertEqual(max(group),float(a['maximum']))

    def test_injections_and_rates(self):
        live = {int(a['file']):int(a['live']) for a in read(RESULT/'live.csv')}
        placements = {(a['file'],a['trial']):a for a in read(RESULT/'placements.csv')}
        data = read(RESULT/'injections.csv.gz')
        self.assertEqual(len(placements),len(SAMPLE)*N)
        self.assertEqual(len(data),len(placements)*len(KINDS)*len(STRENGTH))
        self.assertEqual(len(data),len(set((t['file'],t['trial'],t['kind'],t['hrss22']) for t in data)))
        for t in data:
            a = placements[t['file'],t['trial']]
            delta = float(t['offset'])
            hit = float(t['score'])>CUT and float(t['pre'])<=CUT
            self.assertEqual(int(t['timed']),int(hit and abs(delta)<=.05))
            self.assertEqual(int(t['recovered']),int(hit and -float(a['duration'])-.05<=delta<=.05))
        for a in read(RESULT/'limits.csv'):
            trials = [t for t in data if t['kind']==a['kind'] and t['hrss22']==a['hrss22']]
            self.assertEqual(len(trials),len(placements))
            eps = sum(live[int(t['file'])]*int(t['timed']) for t in trials)/sum(live.values())/N
            self.assertAlmostEqual(eps,float(a['timed_eff']))
            if not a['kind'].startswith('reverse') and float(a['lower95'])>0:
                self.assertAlmostEqual(float(a['limit90_day'])*sum(live.values())/86400*float(a['lower95']),
                                       bound(int(a['high'])))

    def test_strong_replays(self):
        decisions = read(RESULT/'strong.csv.gz')
        orig = {(a['file'],a['trial'],a['kind']):a for a in read(RESULT/'injections.csv.gz')
                if a['kind'] in KINDS[:3] and float(a['hrss22'])==5.}
        self.assertEqual(len(orig),len(decisions))
        for a in decisions:
            t = orig[a['file'],a['trial'],a['kind']]
            self.assertLess(abs(float(a['score'])-float(t['score'])),.003)
            self.assertEqual(a['reason']=='accepted',bool(int(t['timed'])))
        for row in read(RESULT/'losses.csv'):
            self.assertEqual(sum(int(v) for k,v in row.items() if k!='kind'),len(SAMPLE)*N)

    def test_fixed_source(self):
        data = read(RESULT/'phase_trials.csv.gz')
        self.assertEqual(len(data),12*16*3*2*2*2)
        for t in data:
            self.assertAlmostEqual(float(t['a'])*np.log(10),float(t['cycles']))
            self.assertEqual(int(t['rising']),int(int(t['hit']) and float(t['forward'])>float(t['reverse'])))
        for row in read(RESULT/'phase.csv'):
            group = [t for t in data if all(t[k]==row[k] for k in ('kind','hrss22','start','omega'))]
            self.assertEqual(len(group),192)
            self.assertEqual(sum(int(t['hit']) for t in group),int(row['hits']))

    def test_count_scan(self):
        rows = read(RESULT/'passing.csv.gz')
        diag = read(RESULT/'midrange.csv')
        keep = [(int(a['shift']),float(a['score'])) for a in rows if float(a['score'])>19]
        self.assertEqual(Counter(keep),Counter((int(a['shift']),float(a['score'])) for a in diag))
        for a in diag:
            self.assertLessEqual(float(a['score']),float(a['forward'])+.005)
            self.assertAlmostEqual(float(a['ratio']),float(a['forward'])/float(a['reverse']))
            self.assertLessEqual(int(a['label_100ms']),int(a['label_1s']))
        scan = read(RESULT/'count_scan.csv')
        self.assertEqual([int(a['shift']) for a in scan],list(s.SHIFTS))
        for a in scan:
            group = [float(t['score']) for t in rows if t['shift']==a['shift']]
            for field,n in a.items():
                if field.startswith('gt_'):
                    self.assertEqual(sum(q>float(field[3:]) for q in group),int(n))
        summary = read(RESULT/'midrange_counts.csv')
        self.assertEqual(int(summary[0]['real']),int(scan[0]['gt_19']))
        self.assertAlmostEqual(float(summary[0]['mean']),np.mean([int(a['gt_19']) for a in scan[1:]]))

    def test_direction_summary(self):
        source = read(RESULT/'direction.csv.gz')
        for row in read(RESULT/'reversal.csv'):
            group = [t for t in source if t['kind']==row['kind']]
            self.assertEqual(len(group),len(SAMPLE)*N)
            self.assertEqual(len(set((a['file'],a['trial']) for a in group)),len(group))
            rising = [t for t in group if float(t['forward'])>float(t['reverse'])]
            self.assertEqual(len(rising),int(row['prefer_forward']))
            self.assertEqual(sum(int(t['overlap']) for t in rising),int(row['both']))
            self.assertEqual(sum(int(t['overlap']) for t in group),int(row['passed']))

    def test_disjoint_count_sample(self):
        sample = json.loads((HERE/'replication.json').read_text())
        self.assertEqual(len(set(sample)),48)
        self.assertEqual(len(sample),48)
        self.assertTrue(set(sample).isdisjoint(SAMPLE+follow_dates()))
        days = np.linspace(START,END,7)
        for a,b in zip(days,days[1:]):
            self.assertEqual(sum(a<=g<b for g in sample),8)
        self.assertTrue(all(g%4096==0 and START<=g<=END-4096 for g in sample))

    def test_replication(self):
        sample = json.loads((HERE/'replication.json').read_text())
        hashes = json.loads((HERE/'replication_strain.json').read_text())
        self.assertEqual(set(hashes),{filename(g,k) for k in SITES for g in sample})
        self.assertTrue(all(len(v)==64 for v in hashes.values()))
        live = read(RESULT/'repl_live.csv')
        self.assertEqual([int(a['file']) for a in live],sample)
        blocks = {int(a['file']):set(map(int,a['blocks'].split())) for a in live}
        seconds = sum(int(a['live']) for a in live)
        self.assertEqual(seconds,60*sum(map(len,blocks.values())))
        data = read(RESULT/'repl_pass.csv.gz')
        computed = s.soft.scores({k:np.array([float(t[k]) for t in data]) for k in r.FIELDS})
        np.testing.assert_allclose(computed,[float(t['score']) for t in data])
        self.assertEqual(len(data),len(set((a['second'],a['shift']) for a in data)))
        for a in data:
            g,i,h,l,k = [int(a[key]) for key in ('file','block','second','other','shift')]
            self.assertIn(i,blocks[g])
            self.assertIn(k,s.SHIFTS)
            self.assertIn(h-g-i-2,range(60))
            self.assertEqual((h-g-i-2+k)%60,l-g-i-2)
            self.assertGreater(float(a['score']),s.FLOOR)
        summary = read(RESULT/'repl_counts.csv')
        self.assertEqual([int(a['shift']) for a in summary],list(s.SHIFTS))
        for row in summary:
            group = [float(t['score']) for t in data if t['shift']==row['shift']]
            self.assertEqual(int(row['seconds']),seconds)
            self.assertEqual(len(group),int(row['floor']))
            self.assertEqual(sum(q>19 for q in group),int(row['gt19']))
            self.assertEqual(sum(q>25 for q in group),int(row['gt25']))
            self.assertEqual(max(group),float(row['maximum']))

    def test_file_variation(self):
        stats = read(RESULT/'count_summary.csv')
        byfile = read(RESULT/'count_files.csv')
        for a,name in zip(stats,('count_scan.csv','repl_counts.csv')):
            rows = read(RESULT/name)
            k = 'gt19' if name.startswith('repl') else 'gt_19'
            real = int(rows[0][k])
            bg = [int(t[k]) for t in rows[1:]]
            self.assertEqual(int(a['real']),real)
            self.assertAlmostEqual(float(a['mean']),np.mean(bg))
            self.assertAlmostEqual(float(a['fraction']),(1+sum(v>=real for v in bg))/46)
            group = [t for t in byfile if t['sample']==a['sample']]
            self.assertEqual(len(group),48)
            self.assertEqual(sum(int(t['real']) for t in group),real)
            self.assertAlmostEqual(float(a['gap']),(real-np.mean(bg))/sum(float(t['hours']) for t in group))
            self.assertLessEqual(int(a['clusters']),real)
        diff = read(RESULT/'count_difference.csv')[0]
        self.assertAlmostEqual(float(diff['replication_minus_primary']),float(stats[1]['gap'])-float(stats[0]['gap']))

    def test_long_bank(self):
        from long_sweeps import longer,CAL,PROBE
        b = longer()
        self.assertEqual(len(b[0])+len(b[2]),302)
        np.testing.assert_array_equal(b[2][:144],banks()[1][2])
        self.assertTrue(set(CAL).isdisjoint(PROBE))
        self.assertEqual(len(CAL),12)
        self.assertEqual(len(PROBE),12)
        for t in read(RESULT/'coverage.csv'):
            self.assertLessEqual(float(t['bank']),float(t['more_cycles']))
            self.assertLessEqual(float(t['more_cycles']),1.00001)

    def test_paired_search(self):
        from long_sweeps import CAL,PROBE
        summary = read(RESULT/'long_rates.csv')
        self.assertEqual(summary[0]['cal_n'],summary[1]['cal_n'])
        self.assertEqual([a['shapes'] for a in summary],['174','302'])
        keys = ('file','trial','profile','kind','start','hrss22','omega','cycles')
        seen = []
        for a,bg,trials in zip(summary,('passing','long_bg'),('phase_trials','long_inj')):
            noise = read(RESULT/(bg+'.csv.gz'))
            if bg=='long_bg':
                self.assertTrue(all(int(t['shift'])!=0 and int(t['file']) in CAL+PROBE for t in noise))
            cut = float(a['cut'])
            for tag,files in [('cal',CAL),('test',PROBE)]:
                n = sum(int(t['file']) in files and int(t['shift'])!=0 and float(t['score'])>cut for t in noise)
                self.assertEqual(int(a[tag+'_n']),n)
                self.assertAlmostEqual(n/float(a[tag+'_hours']),float(a[tag+'_rate']))
            data = [t for t in read(RESULT/(trials+'.csv.gz')) if float(t['omega'])==10]
            seen.append(Counter(tuple(t[k] for k in keys) for t in data))
            self.assertEqual(len(seen[-1]),192*3*2*2)
            for row in read(RESULT/'long_recovery.csv'):
                if row['shapes']!=a['shapes']:
                    continue
                group = [t for t in data if all(t[k]==row[k] for k in ('kind','start','hrss22'))]
                self.assertEqual(len(group),192)
                self.assertEqual(int(row['hits']),sum(float(t['pre'])<=cut<float(t['score'])
                                and abs(float(t['offset']))<=.05 for t in group))
        self.assertEqual(*seen)

    def test_matched_counts(self):
        from long_sweeps import PROBE
        cuts = read(RESULT/'paired_cuts.csv')
        self.assertEqual(len(cuts),2)
        self.assertEqual(cuts[0]['n'],cuts[1]['n'])
        self.assertEqual(cuts[0]['hours'],cuts[1]['hours'])
        rows = read(RESULT/'paired.csv')
        for q,bg,trials in zip(cuts,('passing','long_bg'),('phase_trials','long_inj')):
            threshold = float(q['cut'])
            data = read(RESULT/(bg+'.csv.gz'))
            self.assertEqual(int(q['n']),sum(int(t['file']) in PROBE and int(t['shift'])!=0 and
                                             float(t['score'])>threshold for t in data))
            signals = [v for v in read(RESULT/(trials+'.csv.gz')) if float(v['omega'])==10]
            for a in rows:
                self.assertEqual(int(a['bank302'])-int(a['bank174']),int(a['gained'])-int(a['lost']))
                self.assertAlmostEqual(float(a['change']),(int(a['gained'])-int(a['lost']))/192)
                if a['mode']=='matched':
                    selected = [v for v in signals if all(v[k]==a[k] for k in ('kind','hrss22','start'))]
                    self.assertEqual(int(a['bank'+q['shapes']]),sum(float(t['pre'])<=threshold<float(t['score'])
                                     and abs(float(t['offset']))<=.05 for t in selected))

    def test_long_scan(self):
        from long_search import HOLD,EXTRA,GRID
        from long_sweeps import longer
        self.assertEqual(HOLD,[g for i,g in enumerate(SAMPLE) if i%4 in (2,3)])
        self.assertEqual(len(HOLD),24)
        self.assertEqual(EXTRA+len(GRID),sum(len(b) for b in longer()[:3]))
        seconds = sum(int(t['live']) for t in read(RESULT/'live.csv') if int(t['file']) in HOLD)
        data = read(RESULT/'long_scan.csv.gz')
        self.assertTrue(all(int(a['file']) in HOLD for a in data))
        self.assertEqual(len(data),len(set((a['second'],a['shift']) for a in data)))
        computed = s.soft.scores({k:np.array([float(t[k]) for t in data]) for k in r.FIELDS})
        np.testing.assert_allclose(computed,[float(t['score']) for t in data])
        summary = read(RESULT/'long_maxima.csv')
        self.assertEqual([int(a['shift']) for a in summary],list(s.SHIFTS))
        for a in summary:
            group = [t for t in data if a['shift']==t['shift']]
            extra = [t for t in group if int(float(t['shape']))>=EXTRA]
            self.assertEqual(int(a['seconds']),seconds)
            self.assertEqual(int(a['n']),len(group))
            self.assertEqual(int(a['long_n']),len(extra))
            self.assertEqual(float(a['maximum']),max(float(t['score']) for t in group))
            self.assertEqual(float(a['long_max']),max((float(t['score']) for t in extra),default=0.))

    def test_paired_binaries(self):
        from long_sweeps import PROBE
        data = read(RESULT/'binary_trials.csv.gz')
        self.assertEqual(len(data),12*32*2*3)
        cuts = read(RESULT/'paired_cuts.csv')
        for a in read(RESULT/'binary.csv'):
            group = [q for q in data if q['kind']==a['kind'] and q['snr']==a['snr']]
            self.assertEqual(Counter(int(q['file']) for q in group),{g:N for g in PROBE})
            self.assertEqual(len(set((q['file'],q['trial']) for q in group)),int(a['n']))
            for t in cuts:
                key = t['shapes']
                for field,output in [('score','pass'),('pre','pre')]:
                    self.assertEqual(int(a[output+key]),sum(float(q[field+key])>float(t['cut']) for q in group))

    def test_peak_replays(self):
        for prefix,source in (('','shifts.csv'),('repl_','repl_counts.csv'),('long_','long_maxima.csv')):
            peaks = read(RESULT/(prefix+'peaks.csv'))
            checks = read(RESULT/(prefix+'replays.csv'))
            scores = read(RESULT/source)
            for a in peaks:
                if int(a['rank'])==1:
                    observed = scores[:1] if a['group']=='real' else scores[1:]
                    self.assertAlmostEqual(float(a['score']),max(float(t['long_max' if prefix=='long_' else 'maximum']) for t in observed))
                matches = [t for t in checks if a['group']==t['group'] and a['rank']==t['rank']]
                self.assertEqual(len(matches),int(a['count']))
                self.assertEqual(sum(float(t['score'])>s.FLOOR and abs(float(t['offset_ms']))<=50
                                     for t in matches),int(a['stable']))

    def test_followup(self):
        data = read(RESULT/'peaks.csv')
        self.assertEqual(Counter(a['group'] for a in data),{'real':5,'shift':5})
        for a in data:
            self.assertIn(int(a['count']),(19,38))
            self.assertGreaterEqual(int(a['stable']),1)
            self.assertLessEqual(float(a['score']),float(a['forward'])+.005)
        for a in read(RESULT/'reversal.csv'):
            self.assertLessEqual(int(a['both']),min(int(a['passed']),int(a['prefer_forward'])))
            self.assertEqual(int(a['total']),N*len(SAMPLE))


if __name__=='__main__':
    unittest.main()
