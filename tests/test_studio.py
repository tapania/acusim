"""Cross-check numerical models independently of the Pilari optimizer."""
from dataclasses import replace
from importlib.util import find_spec
from math import pi
import unittest
from pathlib import Path
import struct
import tempfile

import acusim as ac


class DuctTests(unittest.TestCase):
    def test_workshop_export(self):
        from acusim.studio.fabricate import check_stl
        a,b,c,d=(0,0,0),(1,0,0),(0,1,0),(0,0,1)
        faces=[(a,b,c),(b,a,d),(a,c,d),(c,b,d)]
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder)/"test.stl"
            def write(triangles):
                raw=struct.pack("<80sI",b"fixture",len(triangles))
                for x,y,z in triangles:
                    raw+=struct.pack("<12fH",0,0,0,*x,*y,*z,0)
                p.write_bytes(raw)
            write(faces)
            check_stl(p)
            write(faces[:-1])
            with self.assertRaises(ValueError):
                check_stl(p)

    def test_bad_ducts(self):
        for change in (dict(gap_mm=0),dict(sheet_Pa_s_m=-1),
                       dict(shape='conical',end_cm2=6),
                       dict(loss_curve=[[70,0],[70,1]]),
                       dict(loss_curve=[[0,1],[10,1]]),dict(loss_curve=[[10,0],[20,-1]])):
            d=ac.example('slit')
            d['ducts']['neck'].update(change)
            with self.assertRaises(ValueError):
                ac.validate(d)

    def test_curve_matches_constant(self):
        d=ac.example('reflex')
        e=ac.example('reflex')
        e['ducts']['vent'].update(loss_Np_m=.02,loss_curve=[[60,.05],[200,.05]])
        self.assertAlmostEqual(ac.simulate(d)['summary']['rmse_db'],
                               ac.simulate(e)['summary']['rmse_db'],places=9)


HAVE_SCIENCE = find_spec('numpy') and find_spec('scipy')
if HAVE_SCIENCE:
    import numpy as np
    from acusim.studio import drive, geometry, head, panel, room, search, system
    from acusim.studio.experiments import shelf
    from acusim.studio.verify import assembly
    from acusim.studio.fabricate import panel_layout


@unittest.skipUnless(HAVE_SCIENCE,'requires studio extra')
class StudioTests(unittest.TestCase):
    def test_column_and_mesh(self):
        for t in (geometry.ORIGINAL, geometry.Tower()):
            d,litres,_=geometry.bass(t,[120,200])
            self.assertAlmostEqual(litres,32.5120966793,places=7)
            self.assertEqual(len(panel_layout(t)),18)
            for pitch in [115,75]:
                a=assembly(t,system.Split(200,0,42),[120,200],pitch)
                info=ac.validate(a)
                for k,r in a['outlets'].items():
                    self.assertAlmostEqual(info['mesh']['patch_cm2'][k],r['area_cm2'])

    def test_clearance(self):
        for t in [geometry.Tower(lower=455),geometry.Tower(inlet=8),
                  geometry.Tower(pipe_y=78),geometry.Tower(motor_y=-46)]:
            with self.assertRaises(ValueError):
                geometry.bass(t,[50,100])
        d,litres,_=geometry.bass(geometry.Tower(inlet=3,exit=10,branch=295),[50,100,300])
        self.assertLess(litres,32.5)
        self.assertIn('stub',d['ducts'])
        b=assembly(geometry.Tower(inlet=3,exit=10,branch=295),
                   system.Split(230,0,39),[150,230],100)
        ac.validate(b)
        ac.validate(d)
        self.assertAlmostEqual(ac.simulate(d)['summary']['rmse_db'],
                               ac.simulate(d,reference=True)['summary']['rmse_db'],places=7)

    def test_pilari(self):
        h=system.head_table("studies/pilari/head.csv")
        metrics=[]
        for t,fc in [(geometry.ORIGINAL,150),(geometry.Tower(460,490,275,700),230)]:
            s=system.System(t,np.arange(20.,401.,2.),h,seats=system.HELD)
            split=s.align(fc)
            metrics.append(s.evaluate(split)[0])
            self.assertGreater(metrics[-1]['headroom90_db'],5)
            self.assertGreater(split.head_samples,25)
        self.assertAlmostEqual(metrics[0]['mid_mm'],.635,places=2)
        for k in ('span_db','port_db','mid_mm'):
            self.assertLess(metrics[1][k],metrics[0][k])
        self.assertGreater(metrics[1]['p10_db'],metrics[0]['p10_db'])

    def test_modes(self):
        layers=[[3,2,1250]]
        d,m=panel.laminate(layers)
        f=pi/2*np.sqrt(d/m)*(1/.18**2+1/.22**2)
        a=panel.plate(180,220,layers,.03,[f*.9,f],cells=(6,6))
        self.assertLess(abs(a['modes_hz'][0]/f-1),.0002)
        b=panel.plate(180,220,layers,.03,[f*.9,f],pressure_pa=2,cells=(6,6))
        np.testing.assert_allclose(b['pressure_pa'],2*a['pressure_pa'],rtol=1e-8)

    def test_small_signal(self):
        m=drive.Motor(3.6,.00047,8.47,.000599,3.08,.03991,.014,.0115)
        hz=65
        r=drive.tone(m,32,hz,1)
        s=2j*pi*hz
        z=s*m.mms+m.rms+1/(s*m.cms)+1.204*343**2*m.sd**2/(s*.032)
        v=m.bl/(z*(m.re+s*m.le)+m.bl**2)
        self.assertAlmostEqual(1000*np.sqrt(2)*abs(v/s),r['peak_mm'],delta=.001)
        self.assertLess(r['thd_percent'],.002)
        self.assertLess(r['period_residual'],.001)
        hot=drive.tone(replace(m,bl_drop=.25,stiffness_rise=.5,rise_c=30),32,hz,12,
                       count=2,vent=(.00636,.55,7,1))
        self.assertGreater(hot['thd_percent'],.05)
        self.assertLess(hot['period_residual'],.001)

    def test_balance(self):
        f=np.arange(40,150,5)
        one=np.ones_like(f)
        a=np.array([one,-one*1.04*np.exp(2j*pi*f*40e-6)])
        r=drive.balance(f,a,[one,one],weight=.05)
        self.assertLess(r['vibration_after'],r['vibration_before']/1000)
        self.assertAlmostEqual(r['relative_us'],40,delta=.1)

    def test_measured(self):
        r=np.repeat([1.,1.1,1.3],3)
        f=np.tile([30,40,50],3)
        v=np.exp(2.5+.1*(r-1)-.4*(r-1)**2+.1*np.log(f/40))
        fit=drive.onset_model(r,f,v)
        np.testing.assert_allclose(fit(r,f),v)
        with self.assertRaises(ValueError):
            fit(1.5,35)
        curve=room.excess_loss([40,80],np.exp(-.4*np.array([1.,2.])),[1,1],.4)
        np.testing.assert_allclose(curve,[[40,1],[80,2]])

    def test_room(self):
        f=np.arange(35,91,5)
        p=room.images(f,[5,6,3],[[3,1,1]],[[1,1,1]],order=0)
        np.testing.assert_allclose(p[0,0],.5*np.exp(-4j*pi*f/343))
        a=np.tile([1.,.5],(len(f),1)).T
        opt=room.auxiliary(f,a,[1-a])
        self.assertLess(opt['best']['spatial_db'],.01)
        self.assertEqual(opt['best']['gain'],1.)

    def test_search(self):
        x=np.arange(80)[:,None]
        def run():
            return search.acquire(x,lambda i:(i-27)**2,30,seed=8)
        ids,y=run()
        self.assertEqual(len(set(ids)),30)
        self.assertEqual((ids,y),run())
        self.assertLessEqual(min(y),1)
        self.assertEqual(search.pareto([[1,1],[2,2],[0,2]]),[0,2])
        data=np.array([[[0],[0]],[[1],[5]]])
        self.assertEqual(search.next_experiment(data,[1,1],1)['next'],1)
        q=search.next_experiment(data,[1,1],1,{1:[5]})
        self.assertEqual(q['next'],0)
        self.assertGreater(q['posterior'][1],.99)

    def test_head(self):
        d=head.chamber([300,600],gap=.75,cloth=80,cavities=[
            dict(volume_l=.08,gap_mm=.7,width_mm=80,length_mm=11)])
        self.assertLess(d['nodes']['rear'],2.2)
        self.assertTrue(np.isfinite(head.pattern(d)['pattern_rms_db']))
        f=np.arange(1500,6501,50)
        m=np.ones((len(f),3),complex)
        x=head.upper_split(f,m,m*.5,crossovers=[3400])
        self.assertAlmostEqual(x['gain_db'],6.0206,places=4)
        self.assertEqual(x['polarity'],1)
        self.assertLess(x['cost'],.001)
        eq=shelf(np.arange(100,401,10),np.linspace(76,80,31))
        self.assertLess(eq['held_span_db'],eq['before_db'])
