"""Offline regression and accounting tests for the power-law search."""
import unittest
from report import *
from fit import score as previous_score,decision as previous_rule
from ranking import multiband,screening,pairpow


def rows(k):
    with (OUT/(k+'.csv')).open() as f:return list(csv.DictReader(f))


class Ranking(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.b=banks()
        cls.w=np.tile(d.BAND.astype(float),(2,1))
        rng=np.random.default_rng(1086)
        cls.x=rng.normal(size=(5,2,len(d.F)))+1j*rng.normal(size=(5,2,len(d.F)))
        for j,lag in enumerate([-5,5,0,-1,2]):
            h=(cls.b[2][5+j] if j<2 else cls.b[4][j+85])
            r=np.array([1.,2.8 if j==0 else .7])[:,None]
            p=h*r*np.exp(-2j*np.pi*d.F*(3.25+np.array([0,lag])[:,None]/d.RATE))
            cls.x[j]+=24*p/np.sqrt((cls.w*abs(p)**2).sum())
        cls.v=features(cls.x,cls.w,cls.b)

    def test_harmonic_exhaustive(self):
        p=prior.powers(self.x,self.w,np.concatenate([self.b[0],self.b[2]]))
        h=p[:,0,:,5:-5]
        strongest=np.zeros(len(p))
        for lag in range(11):
            l=p[:,1,:,lag:lag+d.RATE]
            q=np.minimum(MAXR*np.minimum(h,l),2*h*l/np.maximum(h+l,1.e-25))
            strongest=np.maximum(strongest,q.max((1,2)))
        np.testing.assert_allclose(self.v[:,INDEX['R']],strongest,rtol=3e-6)
        self.assertTrue((strongest<=(MAXR+1.e-5)*self.v[:,INDEX['A']]).all())
        for j,z in enumerate(self.v):
            k=int(z[INDEX['shape']]);k=k-36 if k>=66 else k
            i=int(z[INDEX['sample']]);dt=int(z[INDEX['delay']])
            self.assertAlmostEqual(p[j,0,k,i+5],z[INDEX['win_H']],delta=2.e-4)
            self.assertAlmostEqual(p[j,1,k,i+5+dt],z[INDEX['win_L']],delta=2.e-4)
            self.assertEqual(dt+5,p[j,1,k,i:i+11].argmax())

    def test_near_exhaustive(self):
        p=prior.powers(self.x,self.w,np.concatenate(self.b[3:]))
        h=p[:,0,:,5:-5]
        lim=np.maximum(.65*self.v[:,INDEX['A']],12.)[:,None,None]
        strongest=np.full(len(p),-1.)
        for lag in range(11):
            l=p[:,1,:,lag:lag+d.RATE]
            val=np.where((h>lim)&(l>lim),h+l,-1.)
            strongest=np.maximum(strongest,val.max((1,2)))
        self.assertTrue((strongest>0).any())
        np.testing.assert_allclose(self.v[:,INDEX['near']],strongest,rtol=2e-6)

    def test_zero_and_control_banks(self):
        x=np.zeros_like(self.x[:1])
        self.assertTrue((ranks(features(x,self.w,self.b))==-1).all())
        b=analytic_bank()
        z=previous_score(self.x,self.w,b)
        direct=ranks(self.v)
        for k,m in enumerate(('robust','transfer')):
            np.testing.assert_allclose(direct[:,k],previous_rule(z,m),atol=2.e-4)
        self.assertEqual(list(map(len,self.b)),[30,36,72,30,360])

    def test_residual(self):
        h=np.concatenate(self.b[:3])
        ids=np.array([2,91,100])
        ts=np.array([[1536,1531],[2047,2052],[1789,1790]])
        y=h[ids,None,:]*np.exp(-2j*np.pi*ts[:,:,None]/d.RATE*d.F)
        y=y*200/np.linalg.norm(y,axis=2,keepdims=True)
        self.assertLess(multiband(y,self.w,h,ids,ts).max(),1.e-15)
        y[...,d.F>100]*=-1.
        self.assertGreater(multiband(y,self.w,h,ids,ts).min(),100.)

    def test_threshold_tie(self):
        z=self.v[0:1].copy()
        for k,a in [('A',20),('old',12),('lognet',48),('sup_wide',-1),('near',44),
                    ('solo_H',28),('solo_L',25),('chi_H',10),('chi_L',10)]:
            z[:,INDEX[k]]=a
        self.assertTrue(gates(z)[0]['combined'][0])
        z[:,INDEX['near']]+=.01
        self.assertFalse(gates(z)[0]['combined'][0])
        self.assertTrue(gates(z)[0]['win_only'][0])

    def test_screen_slides(self):
        live=np.array([True,True,True,False,True])
        q=screening(self.x,self.w,self.b,live)
        pairs=noise_pairs(self.x,live)
        self.assertEqual(len(q),len(pairs))
        for j in (0,1,2,3,10,14,18,29,len(q)-1):
            h,l,t=pairs[j]
            y=np.stack([self.x[h,0],self.x[l,1]])*np.exp(2j*np.pi*d.F*(t-1))
            p=features(y[None],self.w,self.b)
            self.assertAlmostEqual(q[j],max(p[0,INDEX['small']],p[0,INDEX['A']]),delta=2.e-4)


class Calibration(unittest.TestCase):
    def test_locked(self):
        lock=json.loads(LOCK.read_text())
        self.assertEqual(lock['source'],source())
        self.assertEqual(lock['cal'],digest(OUT/'cal_noise.csv.gz'))
        x=load('cal','noise');sl=x['shift']!=0
        self.assertEqual(sl.sum(),72500)
        for m,f in lock['floors'].items():
            self.assertEqual(threshold(x[m][sl]),f)
            self.assertEqual((x[m][sl]>f).sum(),120)
        old=read(ORIG/'results/analytic_cal_noise.csv.gz')
        for k,m in (('logs','robust'),('previous','analytic')):
            f=lock['floors'][k]
            np.testing.assert_array_equal(x[k]>f,old[m]>f)

    def test_design(self):
        e=load('target','events')
        a=e['event']=='GW190805_211137'
        self.assertEqual(a.sum(),38)
        self.assertEqual((e['combined']>0).sum(),0)
        self.assertEqual((e['previous'][a]>0).sum(),38)
        self.assertEqual((e['win_only'][a]>0).sum(),16)


class Validation(unittest.TestCase):
    def test_hashes_and_inputs(self):
        from confirm_soft import CONF,frozen
        from soft import calibrate
        from extra_pairs import EXTRA
        record=json.loads(CONF.read_text())
        self.assertEqual(record['source'],frozen())
        self.assertEqual(record['floors'],calibrate())
        allfiles=(*FILES,*EXTRA)
        self.assertEqual(len(set(allfiles)),18)
        manifests=[]
        for tag in (*TAGS,'extra'):
            manifests.extend(json.loads((ROOT/(tag+'.json')).read_text()))
        self.assertEqual(set(manifests),{filename(g,d) for g in allfiles for d in IFOS})
        self.assertEqual(len(manifests),36)

    def test_pairing(self):
        for tag in (*TAGS,'extra'):
            t=load(tag,'trials')
            for k in KINDS:
                sel=t['kind']==k
                for field in ('gps','snr','epoch','Hphase','ratio','lag'):
                    np.testing.assert_array_equal(t[field][sel],t[field][::5])
            self.assertTrue(((t['p']>=1.1)&(t['p']<2.1)).all())
            self.assertEqual(len(np.unique(t['gps'])),len(t['gps'])//5)
            gt=load(tag,'glitch_trials')
            for k in KINDS[:3]:
                a=(gt['kind']==k)&(gt['glitch_tile']==1)
                b=(gt['kind']==k)&(gt['glitch_tile']==0)
                for field in ('label_second','epoch','snr','p','a','Hphase','Lphase','lag','block'):
                    np.testing.assert_array_equal(gt[field][a],gt[field][b])
                self.assertTrue((abs(gt['gps'][a]-gt['gps'][b])>=8).all())

    def test_bootstrap(self):
        self.assertEqual(W.shape,(462,6))
        self.assertEqual(REP.sum(),46656)
        self.assertTrue((W.sum(1)==6).all())
        bg=load('mergers','noise')
        _,rep=floors(bg)
        for j in (0,145,461):
            for m in ['previous','combined']:
                v=np.concatenate([np.tile(bg[m][(bg['shift']!=0)&(bg['file']==g)],n)
                      for g,n in zip(MERGERS,W[j])])
                self.assertEqual(rep[m][j],threshold(v))

    def test_matched(self):
        from validation import add,labels,CHECK
        for tag in (*TAGS,'extra'):
            bg=add(load(tag,'noise'))
            y=add(load(tag,'trials'))
            gl=labels(tag,bg)[1]
            sl=bg['shift']!=0
            self.assertEqual((~sl).sum(),len(np.unique(bg['gps'][~sl])))
            self.assertGreater((sl&gl).sum(),0)
            for x in (bg,y):
                z=np.stack([x[k] for k in FIELDS],axis=1)
                np.testing.assert_array_equal(ranks(z),np.stack([x[m] for m in METHODS],axis=1))
                self.assertTrue((x['soft']<=x['weighted']).all())
                self.assertTrue((x['soft']>=x['combined']).all())
            for mode in ('fixed','matched'):
                records=[r for r in rows('validation_'+tag+'_rates') if r['mode']==mode]
                cuts={r['method']:float(r['floor']) for r in records}
                for m in CHECK:
                    if mode=='matched':
                        self.assertEqual(threshold(bg[m][sl]),cuts[m])
                        self.assertEqual((bg[m][sl]>cuts[m]).sum(),sl.sum()//600)
                for r in records:
                    sel={'slides':sl,'zero':~sl,'glitch':~sl&gl,'glitch_slide':sl&gl,
                         'other_slide':sl&~gl,'other_zero':~sl&~gl}[r['scope']]
                    self.assertEqual(sel.sum(),int(r['n']))
                    self.assertEqual((bg[r['method']][sel]>cuts[r['method']]).sum(),int(r['hits']))
                for r in rows('validation_'+tag+'_changes'):
                    if r['sample']!='regular' or r['mode']!=mode:continue
                    a=r['reference'];b=r['method']
                    ix=y['kind']==r['kind']
                    if int(r['snr']):ix&=y['snr']==int(r['snr'])
                    u=y[a][ix]>cuts[a];v=y[b][ix]>cuts[b]
                    self.assertEqual((u&~v).sum(),int(r['lost']))
                    self.assertEqual((~u&v).sum(),int(r['gained']))

    def test_event_replays(self):
        from soft import add
        for tag in ('mergers','target'):
            e=add(load(tag,'events'))
            self.assertEqual(len(np.unique(e['event'])),6 if tag=='mergers' else 2)
            for name in set(e['event']):
                self.assertEqual((e['event']==name).sum(),38)
            for m in ('combined','soft'):
                for r in rows('validation_mergers_rates'):
                    if r['method']==m:self.assertEqual((e[m]>float(r['floor'])).sum(),0)



    def test_overlap_repair(self):
        from extra_pairs import EXTRA
        r=json.loads((OUT/'overlap_check.json').read_text())
        self.assertEqual(r['original_hash'],digest(OUT/'extra_trials.csv.gz'))
        self.assertEqual(r['labels_hash'],digest(ROOT/'extra_labels.csv'))
        self.assertEqual(r['unchanged_rows'],11180)
        gt=load('extra','glitch_trials')
        self.assertEqual(r['added_rows'],len(gt['gps']))
        self.assertEqual(set(gt['file']),set(EXTRA))
        with (ROOT/'extra_labels.csv').open() as f:
            seconds={int(r['tile']) for r in csv.DictReader(f)}
        self.assertTrue(set(gt['label_second']).issubset(seconds))
        self.assertEqual(len(set(gt['label_second'])),126)

    def test_equal_counts(self):
        for r in rows('unshifted'):
            self.assertEqual(int(r['accepted']),int(r['seconds'])//600)
        for tag in (*TAGS,'extra'):
            for r in rows('validation_'+tag+'_boundary'):
                self.assertGreater(float(r['cut']),float(r['cap']))
                self.assertLessEqual(float(r['loss95_best']),float(r['loss95'])+1e-8)
                self.assertGreaterEqual(float(r['loss95_worst']),float(r['loss95'])-1e-8)


if __name__=='__main__':
    unittest.main()
