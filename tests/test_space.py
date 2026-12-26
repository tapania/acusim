import cmath
import csv
from copy import deepcopy
import json
import math
from pathlib import Path
import unittest

import acusim as ac
from acusim.design import probe_plane
from test_api import cli


def room_job():
    d=ac.example()
    del d["sweep"]
    d.update(hz=[70, 125, 180])
    return dict(design=d, size_m=[4,3,6], absorption=[1]*6, order=1,
                sources=[{"position_m":[2,1,1]}], listeners_m=[[2,1,3]])


def pressure(row,k=0):
    return complex(*row["fields"][k]["pa"])


class Space(unittest.TestCase):
    def test_examples(self):
        for cmd in ("room","simulate","impulse"):
            path="studies/workflows/"+("field" if cmd=="simulate" else cmd)+".json"
            d=json.loads(Path(path).read_text())
            result=getattr(ac,cmd)(d)
            self.assertEqual(result,json.loads(cli(cmd,path)))
            if cmd=="room":
                self.assertEqual(result["paths"],150)
                for row in result["samples"]:
                    self.assertAlmostEqual(row["fields"][1]["spl_db"],row["fields"][2]["spl_db"],delta=.3)
            if cmd=="simulate":
                data=list(csv.DictReader(cli(cmd,path,"--csv").splitlines()))
                self.assertEqual(len(data),60)
                self.assertEqual(data[0]["probe"],"p0")
                self.assertGreater(abs(pressure(result["samples"][0])),abs(pressure(result["samples"][0],-1)))

    def test_points(self):
        d=room_job()["design"]
        d["points_mm"]=probe_plane([-200,0,50],[400,0,0],[0,0,500],(3,3))
        self.assertEqual(d["points_mm"][4],[0,0,300])
        a=ac.simulate(d)
        self.assertEqual(a["points_mm"],d["points_mm"])
        self.assertNotIn("angles_deg",a)
        self.assertEqual(ac.analyze(d,probe="p2")["probe"],"p2")
        for r in a["samples"]:
            self.assertAlmostEqual(pressure(r,0),pressure(r,2))
            self.assertGreater(abs(pressure(r,1)),abs(pressure(r,4)))
        for invalid in (dict(angles_deg=[[0,0]]),dict(distance_m=1),dict(points_mm=[[1,1,-1]]),
                        dict(bem={"box_mm":[100,100,150]},points_mm=[[0,0,0]])):
            with self.assertRaises(ValueError):
                ac.validate({**d,**invalid})
        with self.assertRaises(ValueError):
            probe_plane([0]*3,[1,1,0],[2,2,0])

    def test_room_direct_and_first_image(self):
        job=room_job()
        d=job["design"]
        dry=ac.simulate({**d,"distance_m":2})
        free=ac.room(job)
        self.assertEqual(free["paths"],1)
        self.assertAlmostEqual(free["modes"][0]["hz"],343/12)
        self.assertEqual(free["modes"][0]["kind"],"axial")
        self.assertEqual(free["volume_m3"],72)
        self.assertAlmostEqual(free["sabine_rt60_s"],24*math.log(10)*72/(343*108))
        self.assertAlmostEqual(free["direct"][0]["arrival_ms"],2*1000/343)
        job["absorption"][2]=.75
        floor=ac.room(job)
        self.assertEqual(floor["paths"],2)
        ref=ac.simulate({**d,"distance_m":math.sqrt(8),"angles_deg":[[0,-45]]})
        for x,y,z,t in zip(free["samples"],dry["samples"],floor["samples"],ref["samples"]):
            self.assertAlmostEqual(pressure(x),pressure(y))
            self.assertAlmostEqual(pressure(z),pressure(y)+.5*pressure(t))
            self.assertAlmostEqual(complex(*z["fields"][0]["direct_pa"]),pressure(y))
        job["sources"]*=2
        job["sources"][1]={**job["sources"][0],"polarity":-1}
        for row in ac.room(job)["samples"]:
            self.assertAlmostEqual(pressure(row),0)
        job["sources"]=[dict(position_m=[2,1,1],yaw_deg=180)]
        self.assertAlmostEqual(pressure(ac.room(job)["samples"][1]),0)

    def test_room_high_orders(self):
        job=room_job()
        job.update(order=3, absorption=[0]*6)
        result=ac.room(job)
        self.assertEqual(result["paths"],63)
        self.assertIsNone(result["sabine_rt60_s"])
        # Perfect front wall. Reflection departs toward +z and travels 8 m.
        job["absorption"]=[1,1,1,1,1,0]
        job["sources"][0].update(delay_ms=1,gain_db=6)
        wet=ac.room(job)
        self.assertEqual(wet["paths"],2)
        a,b=[ac.simulate({**job["design"],"distance_m":d})["samples"][0] for d in [2,8]]
        expected=(pressure(a)+pressure(b))*10**.3*cmath.exp(-2j*math.pi*.001*70)
        self.assertAlmostEqual(expected,pressure(wet["samples"][0]))
        job=room_job()
        job["design"]=json.loads(Path("studies/lumi/check.acusim.json").read_text())
        with self.assertRaises(ValueError):
            ac.room(job)
        job["omni_probe"]="far_front"
        self.assertAlmostEqual(pressure(ac.room(job)["samples"][0]),
            pressure(ac.simulate(job["design"])["samples"][0],3)*.5*cmath.exp(-2j*math.pi*24/343))

    def test_dft_and_impulse(self):
        d=room_job()["design"]
        d["angles_deg"]=[[0,0],[30,0]]
        settings=dict(sample_rate_hz=2048,fft_size=128,taper=0,low_hz=40,high_hz=800,probe=1)
        a=ac.impulse(d,**settings)
        self.assertEqual(a["band_hz"],[48,800])
        v=a["impulse_pa"]
        def dft(k):
            return sum(x*cmath.exp(-2j*math.pi*k*i/128) for i,x in enumerate(v))
        for k in (0,1,2,51,64):
            self.assertAlmostEqual(dft(k),0)
        d["hz"]=[16*k for k in range(3,51)]
        for i,row in enumerate(ac.simulate(d)["samples"]):
            self.assertAlmostEqual(dft(i+3),pressure(row,1))
        self.assertAlmostEqual(a["step_pa"][-1],0)
        self.assertAlmostEqual(a["step_pa"][5],sum(v[:6]))
        d["drivers"]["woofer"]["delay_ms"]=5000/2048
        shifted=ac.impulse(d,**settings)
        for k,x in enumerate(v):
            self.assertAlmostEqual(x,shifted["impulse_pa"][(k+5)%128])
        job=room_job()
        d=job.pop("design")
        d["distance_m"]=2
        net={"connections":{"woofer":["in","0"]}}
        u=ac.impulse(d,sample_rate_hz=2048,fft_size=128)
        w=ac.impulse(d,sample_rate_hz=2048,fft_size=128,crossover=net,room=job)
        for x,y in zip(u["impulse_pa"],w["impulse_pa"]):
            self.assertAlmostEqual(x,y)

    def test_invalid_space(self):
        job=room_job()
        for bad in (dict(size_m=[0,1,4]), dict(order=-1), dict(absorption=[1]*5+[1.1]),
                    dict(listeners_m=[[2,1,1]]), dict(sources=[]),dict(sources=[{}]),
                    dict(omni_probe="z"),dict(unknown=None)):
            with self.assertRaises(ValueError):
                ac.room({**job,**bad})
        for bad in (dict(fft_size=1000),dict(probe=4),dict(low_hz=30000),dict(taper=.7),
                    dict(sample_rate_hz=2000,low_hz=999),dict(crossover=None),dict(room={})):
            with self.assertRaises(ValueError):
                ac.impulse(job["design"],**bad)
