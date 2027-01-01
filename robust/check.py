"""Offline cross-checks using synthetic spectra and the archived scores."""
from study import *
from metrics_run import W,REP,rematch
from fit import PENALTY
from family import ALL,TRAIN,HOLD
from overlaps import unit,overlap,weights
import unittest


def csv_rows(name):
    with (OUT/name).open() as f:
        return list(csv.DictReader(f))


class Filters(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.b=bank()
        cls.w=np.broadcast_to(d.BAND.astype(float),(2,len(d.F)))
        rng=np.random.default_rng(81471)
        x=rng.normal(size=(4,2,len(d.F)))+1j*rng.normal(size=(4,2,len(d.F)))
        for j,lag in enumerate([-5,5,0,3]):
            h=cls.b[5][j+17]*np.exp(-2j*np.pi*d.F*(3.25+np.array([0,lag])[:,None]/d.RATE))
            x[j]+=25*h/np.sqrt((cls.w*abs(h)**2).sum())
        cls.x=x

    def test_exact_veto(self):
        z=score(self.x,self.w,self.b)
        self.assertTrue((z[:,0,0]>MIN_POWER).all())
        p=prior.powers(self.x,self.w,np.concatenate(self.b[4:]))
        L=d.LAG
        for k in range(3):
            lower=np.maximum(z[:,0,0],z[:,k,0])[:,None,None]
            sup=np.full(len(p),-1.)
            for j in range(2*L+1):
                h=p[:,0,:,L:-L]
                l=p[:,1,:,j:j+d.RATE]
                sup=np.maximum(sup,np.where((h>lower)&(l>lower),h+l,-1.).max((1,2)))
            self.assertTrue((sup>0).any())
            np.testing.assert_allclose(sup,z[:,6,k],rtol=2e-6)

    def test_runner_up(self):
        a=np.full((2,7,3),-1.)
        a[:,0,:]=[20,42,42]
        a[:,3,0]=13
        a[:,4]=[23,65,46]  # 23+23 is best minimum, 22+43 beats sum cut
        a[0,6,0]=65
        a[1,6,0]=50
        self.assertEqual(list(decision(a,'single')),[20,20])
        self.assertEqual(list(decision(a,'any')),[-1,20])

    def test_noise_pool(self):
        ws=[self.w*(j+1) for j in range(8)]
        p=pool(ws)
        np.testing.assert_allclose(p,self.w*2/(1/4+1/5))
        v=dict(variants(ws))
        self.assertEqual(len(v),19)
        for tag in ('half1','omit2','one0','all'):
            self.assertTrue((v[tag][:,~d.BAND]==0).all())
        for i in range(0,4096,64):
            r=reference(range(0,4096,64),i)
            self.assertTrue(i not in r and r[0]==i^64 and len(set(r))==8)

    def test_screen(self):
        live=np.array([True,True,False,True])
        pairs=noise_pairs(self.x,live)
        sc=screen(self.x,self.w,self.b,live,False)
        for i in (0,1,2,3,7,len(sc)-1):
            h,l,t=pairs[i]
            x=np.stack((self.x[h,0],self.x[l,1]))*np.exp(2j*np.pi*d.F*(t-1))
            z=score(x[None],self.w,self.b)
            self.assertAlmostEqual(sc[i],z[0,:3,0].max(),delta=3e-4)

    def test_legacy_reduction(self):
        z=score(self.x,self.w,self.b,True)
        y=score(self.x,self.w,self.b)
        np.testing.assert_array_equal(decision(z,'single'),decision(y,'single'))
        np.testing.assert_array_equal(decision(z,'any'),decision(y,'any'))
        self.assertEqual(list(map(len,self.b)),[30,36,36,30,48,312])


class Clock(unittest.TestCase):
    def test_convergence(self):
        rows=csv_rows('profiles.csv')
        self.assertEqual(tuple(float(r['ratio']) for r in rows),ALL)
        self.assertTrue(set(TRAIN).isdisjoint(HOLD))
        for r in rows:
            self.assertLess(abs(float(r['achieved'])-float(r['ratio'])),4e-9)
            for k,lim in [('max_G_over_q',3e-12),('time_change',6e-7),('gain_change',1e-7)]:
                self.assertLess(float(r[k]),lim)
        for r in csv_rows('templates.csv'):
            self.assertLess(float(r['fractional_wave_change']),6e-7)

    def test_inverse(self):
        s=np.linspace(.1,60,8601)
        for time,label in profiles():
            self.assertTrue((time(s,1)<0).all())
            np.testing.assert_allclose(label(time(s)),s,atol=2e-7,rtol=0.)
            np.testing.assert_allclose(label(time(s),1)*time(s,1),1.,atol=1e-5,rtol=0.)

    def test_overlap(self):
        b=unit(bank()[1],weights())
        np.testing.assert_allclose(overlap(b,b),1.,atol=1e-6)
        o=read(OUT/'overlaps.csv')
        self.assertEqual(len(o['dense']),512)
        for k in ('transfer','dense'):
            self.assertTrue((o[k]>=o['base']).all() and (o[k]<1.00001).all())
        self.assertEqual(set(o['profile']),set(range(3,7)))


class Results(unittest.TestCase):
    def test_lock(self):
        v=json.loads(LOCK.read_text())
        self.assertEqual(v['source'],source())
        self.assertEqual(v['cal_hash'],digest(OUT/'cal_noise.csv.gz'))
        a=read(OUT/'cal_noise.csv.gz')
        sl=a['shift']!=0
        self.assertEqual(sl.sum(),v['seconds'])
        for m in METHODS:
            self.assertEqual(floor(a[m][sl]),v['floors'][m])
            self.assertEqual((a[m][sl]>v['floors'][m]).sum(),120)

    def test_target(self):
        e=read(OUT/'target_events.csv')
        self.assertEqual(len(e['variant']),38)
        i=np.char.startswith(e['variant'],'one')
        self.assertEqual(i.sum(),16)
        self.assertEqual((e['single'][i]>15.53).sum(),9)
        self.assertTrue((e['support']-e['sum_log']>PENALTY).all())
        for m in ('any','robust','transfer','dense'):
            self.assertTrue((e[m]==-1).all())

    def test_sensitivity(self):
        x=read(OUT/'test_trials.csv.gz')
        bg=read(OUT/'test_noise.csv.gz')
        self.assertEqual(len(x['gps']),9216)
        for k in KINDS:
            flag=x['kind']==k
            self.assertEqual(set(x['file'][flag]),set(FRESH))
            np.testing.assert_array_equal(x['gps'][flag],x['gps'][::4])
            np.testing.assert_array_equal(x['snr'][flag],x['snr'][::4])
        self.assertEqual(len(set(bg['gps'][bg['shift']==0])),21436)
        self.assertEqual((bg['shift']!=0).sum(),140456)
        for scheme in ('fixed','matched'):
            cut={r['method']:float(r['floor']) for r in csv_rows('rates.csv') if r['mode']==scheme}
            for m in METHODS:
                if scheme=='matched':
                    self.assertEqual((bg[m][bg['shift']!=0]>cut[m]).sum(),234)
                else:
                    self.assertEqual(cut[m],json.loads(LOCK.read_text())['floors'][m])
            for r in csv_rows('sensitivity.csv'):
                if r['mode']!=scheme:continue
                flag=x['kind']==r['kind']
                if int(r['snr']):flag&=x['snr']==int(r['snr'])
                self.assertEqual(flag.sum(),int(r['n']))
                self.assertEqual((x[r['method']][flag]>cut[r['method']]).sum(),int(r['hits']))
            for r in csv_rows('differences.csv'):
                if r['mode']!=scheme or int(r['snr']):continue
                ix=x['kind']==r['kind']
                a=x[r['reference']][ix]>cut[r['reference']]
                b=x[r['method']][ix]>cut[r['method']]
                self.assertEqual((a&~b).sum(),int(r['lost']))
                self.assertEqual((~a&b).sum(),int(r['gained']))

    def test_resampling(self):
        self.assertEqual(W.shape,(462,6))
        self.assertEqual(sum(REP),46656)
        self.assertTrue((W.sum(axis=1)==6).all())
        bg=read(OUT/'test_noise.csv.gz')
        replicas=rematch(bg)
        for j in (0,100,461):
            for m in METHODS:
                draws=[np.tile(bg[m][(bg['file']==g)&(bg['shift']!=0)],n) for g,n in zip(FRESH,W[j])]
                self.assertEqual(floor(np.concatenate(draws)),replicas[m][j])

    def test_stress_and_glitches(self):
        a=read(OUT/'test_stress.csv')
        b=read(OUT/'test_trials.csv.gz')
        self.assertEqual(len(a['kind']),48*4*19)
        for m in METHODS:
            z=a['variant']==('one0' if m in GROUP else 'all')
            v={(t,k):r for t,k,r in zip(b['gps'],b['kind'],b[m])}
            np.testing.assert_array_equal(a[m][z],[v[t,k] for t,k in zip(a['gps'][z],a['kind'][z])])
        for r in csv_rows('perturb_summary.csv'):
            if r['kind']=='glitch' and r['variant']=='all':
                for m in OTHER:
                    self.assertEqual(int(r[m]),len({q['tile'] for q in csv_rows('glitches.csv') if q[m]=='1'}))
        e=read(OUT/'test_events.csv')
        self.assertEqual(len(set(e['event'])),6)
        hits=e['robust']>json.loads(LOCK.read_text())['floors']['robust']
        self.assertEqual(set(e['event'][hits]),{'GW190805_211137'})
        self.assertEqual(hits.sum(),38)

    def test_surrogate(self):
        from surrogate import power_law,scales,exponent
        c=profiles()[0]
        for a in (1.75,7.,9.5):
            q=wave(c,2.,a,plain=True)[0]
            np.testing.assert_allclose(q,power_law(1.,a),atol=2e-14)
            tau,dur=scales(1.7,a,35,350)
            self.assertAlmostEqual(exponent(dur,a,35,350),1.7)
            self.assertAlmostEqual(35*(1-dur/tau)**(-1.7),350)
        p=csv_rows('surrogate.csv')[36:]
        self.assertEqual(len(p),512)
        self.assertGreater(min(float(r['power']) for r in p),.99)
        np.testing.assert_allclose([float(r['log']) for r in p],read(OUT/'overlaps.csv')['equal_cycles'],atol=2e-6)


    def test_numpy_generator(self):
        import power_bank as gen
        from surrogate import power_law,scales
        self.assertEqual(len(gen.parameters()),36)
        for p,a in gen.parameters():
            _,duration=scales(p,a,35,350)
            t=(np.arange(d.N)-d.N)/d.FS+duration
            f,s=gen.sweep(t,p,a)
            h=d.fft.rfft(s)/d.FS
            np.testing.assert_allclose(h,power_law(p,a),rtol=1.e-9,atol=2.e-13)
            self.assertTrue(np.all(np.diff(f[f>0])>0))

    def test_analytic_replay(self):
        from analytic_test import pair
        q=pair('cal_noise');b=pair('test_noise');t=pair('test_trials')
        for r in csv_rows('analytic_summary.csv'):
            data=q if r['mode']=='fixed' else b
            cut=floor(data['analytic'][data['shift']!=0])
            self.assertEqual(cut,float(r['floor']))
            k=r['kind']
            if k in KINDS:
                sel=t['kind']==k
                hits=(t['analytic'][sel]>cut).sum()
                self.assertEqual(hits,int(r['hits']))
                self.assertEqual(hits-int(r['clock_hits']),int(r['gained'])-int(r['lost']))
            if k=='slides':
                self.assertEqual((b['analytic'][b['shift']!=0]>cut).sum(),int(r['hits']))

    def test_disjoint_references(self):
        z=read(OUT/'test_stress.csv')
        y=read(OUT/'halves.csv.gz')
        x=read(OUT/'test_trials.csv.gz')
        for key in ('file','kind','gps'):np.testing.assert_array_equal(x[key],y[key])
        for r in csv_rows('halves_summary.csv'):
            k=r['kind'];m=r['method'];i=x['kind']==k
            a=x[m] if m in GROUP else y[m+'_half1']
            b=y[m+('_one4' if m in GROUP else '_half2')]
            t=json.loads(LOCK.read_text())['floors'][m]
            self.assertEqual(((a[i]>t)!=(b[i]>t)).sum(),int(r['flips']))
        for m in METHODS:
            for tag in (('one4',) if m in GROUP else ('half1','half2')):
                flag=z['variant']==tag
                value={(t,k):r for t,k,r in zip(y['gps'],y['kind'],y[m+'_'+tag])}
                np.testing.assert_array_equal(z[m][flag],[value[t,k] for t,k in zip(z['gps'][flag],z['kind'][flag])])

    def test_failures(self):
        for r in csv_rows('diagnosis.csv'):
            if r['case']=='GW190805_211137' and r['model'] in ('added360','additional4096'):
                self.assertEqual(float(r['qualified_sum']),-1.)
        s=read(OUT/'test_trials.csv.gz')
        ix=(s['kind']=='log')&(s['pool']>14.6454)&(s['robust']<0)
        self.assertEqual(list(s['gps'][ix]),[1249073795.])
        for m in ('dense','transfer'):self.assertTrue((s[m][ix]>16).all())


if __name__=='__main__':
    unittest.main()
