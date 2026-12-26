from concurrent.futures import ThreadPoolExecutor
from copy import deepcopy
import json
import math
from pathlib import Path
import unittest

import acusim as ac
from test_api import cli


def fixture(name):
    return json.loads(Path("studies/workflows", name+".json").read_text())


def put(d, path, value):
    fields = path.split(".")
    for key in fields[:-1]:
        d = d[key]
    d[fields[-1]] = value


class Analysis(unittest.TestCase):
    def test_installed_jobs(self):
        from acusim.box import design_box
        self.assertEqual(ac.catalog(),json.loads(cli("catalog")))
        for key in ac.catalog()["jobs"]:
            d=ac.job(key)
            self.assertEqual(d,json.loads(cli("job",key)))
            if key=="box":
                self.assertTrue(ac.validate(design_box(d)["design"])["valid"])
            else:
                cmd={"field":"simulate","parts":"crossover"}.get(key,key)
                self.assertTrue(getattr(ac,cmd)(d))
        self.assertIn("unknown job",cli("job","missing",ok=False))

    def test_lr2_blocked(self):
        d = ac.example()
        d.pop("goal")
        d["nodes"]["box"] = 0
        driver = d["drivers"]["woofer"]
        driver.update(l2_mH=1.5, r2_ohm=4.2)
        r = ac.analyze(d)
        for row in r["samples"]:
            jw = 2j*math.pi*row["hz"]
            z = 5.8 + jw*.0004 + 4.2*(jw*.0015)/(4.2+jw*.0015)
            v = row["drivers"]["woofer"]
            self.assertAlmostEqual(v["abs_z_ohm"], abs(z))
            self.assertAlmostEqual(v["copper_w"], (2.83/abs(z))**2*5.8)
            self.assertAlmostEqual(v["watts"], (2.83/abs(z))**2*z.real)
            self.assertIsNone(row["group_delay_ms"])
            self.assertIsNone(row["linear_limit_spl_db"])
        del driver["l2_mH"]
        with self.assertRaises(ValueError):
            ac.validate(d)

    def test_delay_corners(self):
        d = ac.example("sealed")
        d.pop("sweep")
        d.update(hz=[22, 38, 70, 125, 190, 280, 400, 440], goal={"band_hz":[125, 400]})
        a = ac.analyze(d)
        d["drivers"]["woofer"]["delay_ms"] = 81
        b = ac.analyze(d, unwrap_delay_ms=81+1000/343)
        for x,y in zip(a["samples"][1:-1], b["samples"][1:-1]):
            self.assertAlmostEqual(x["group_delay_ms"]+81, y["group_delay_ms"])
        self.assertIsNone(a["samples"][0]["group_delay_ms"])
        self.assertIsNone(a["samples"][-1]["group_delay_ms"])
        self.assertIsNone(a["sweep_limit"])
        s = a["samples"]
        ref = (s[0]["spl_db"] + s[1]["spl_db"])/2 + 3
        cutoff = ac.analyze(d, reference_db=ref)["corners"]["f3"]
        self.assertAlmostEqual(cutoff["lower_hz"], math.sqrt(22*38))
        self.assertIsNone(cutoff["upper_hz"])
        self.assertTrue(cutoff["crossings"][0]["rising"])

    def test_level_limits_scale(self):
        d = ac.example("reflex")
        d["goal"].pop("vary")
        d["drivers"]["woofer"]["max_v_rms"] = 1.415
        a = ac.analyze(d)
        self.assertEqual(a, json.loads(cli("analyze", "-", stdin=json.dumps(d))))
        self.assertAlmostEqual(a["sweep_limit"]["margin_db"], -20*math.log10(2))
        d["drivers"]["woofer"]["volts"] *= .5
        b = ac.simulate(d)
        for row, trial in zip(a["samples"], b["samples"]):
            self.assertAlmostEqual(row["linear_limit_spl_db"], trial["fields"][0]["spl_db"])
        del d["drivers"]["woofer"]["max_v_rms"]
        d["goal"] = {"max_w": b["summary"]["max_w"]*.25}
        c = ac.analyze(d)
        self.assertAlmostEqual(c["sweep_limit"]["margin_db"], -10*math.log10(4))
        self.assertEqual(c["sweep_limit"]["constraint"], "goal.max_w")

    def test_passive_analysis(self):
        d = ac.example()
        d.pop("goal")
        circuit = dict(connections={"woofer":["branch","0"]},
                       parts={"R":{"from":"in","to":"branch","r_ohm":4,"max_w":.2}})
        a = ac.analyze(d, crossover=circuit)
        ref = ac.crossover(dict(design=d, **circuit))
        for x,y in zip(a["samples"],ref["samples"]):
            self.assertAlmostEqual(x["spl_db"],y["fields"][0]["spl_db"])
            self.assertEqual(x["limit"]["constraint"],"parts.R.max_w")
            self.assertAlmostEqual(x["limit"]["margin_db"],10*math.log10(.2/y["parts"]["R"]["watts"]))

    def test_stratified_replay(self):
        job = fixture("tolerance")
        job["samples"] = 25
        d = job["design"]
        result = ac.tolerance(job)
        self.assertEqual(result, json.loads(cli("tolerance", "-",stdin=json.dumps(job))))
        for key,(a,b) in job["ranges"].items():
            bins = sorted(int(25*(r["values"][key]-a)/(b-a)) for r in result["trials"])
            self.assertEqual(bins,list(range(25)))
        traces = []
        for trial in result["trials"]:
            sample = deepcopy(d)
            for path, value in trial["values"].items():
                put(sample,path,value)
            ref = ac.simulate(sample,reference=True)
            traces.append([r["fields"][0]["spl_db"] for r in ref["samples"]])
            for key in ("rmse_db","max_peak_mm","max_w","max_duct_m_s"):
                self.assertAlmostEqual(ref["summary"][key],trial["summary"][key])
        for row,levels in zip(result["envelope"],zip(*traces)):
            self.assertAlmostEqual(row["min_db"],min(levels))
            self.assertAlmostEqual(row["p50_db"],sorted(levels)[12])
            self.assertAlmostEqual(row["max_db"],max(levels))
        worst = ac.simulate(result["worst_design"],summary=True)
        self.assertEqual(result["trials"][result["worst_index"]]["summary"],worst["summary"])
        self.assertEqual(result["passed"],sum(t["summary"]["feasible"] for t in result["trials"]))
        d["threads"] = 3
        with ThreadPoolExecutor(2) as pool:
            for other in pool.map(ac.tolerance,[job,job]):
                other["worst_design"].pop("threads")
                self.assertEqual(result,other)
        job["seed"] += 1
        self.assertNotEqual(ac.tolerance(job)["trials"],result["trials"])

    def test_tolerance_bem_and_imported(self):
        d = ac.example("cabinet")
        d.pop("sweep",None)
        d["hz"] = [117,200]
        r = ac.tolerance(d,{"nodes.box":[4,6]},samples=8)
        self.assertEqual(r["bem_solves"],2)
        self.assertEqual(r["network_sweeps"],11)
        lumi = json.loads(Path("studies/lumi/check.acusim.json").read_text())
        self.assertEqual(ac.analyze(lumi,probe="axis_1m")["probe"],"axis_1m")
        s = ac.tolerance(lumi,{"drivers.HE.re_ohm":[3.8,4.56]},samples=5)
        self.assertEqual(s["nominal"],ac.simulate(lumi,summary=True)["summary"])
        self.assertAlmostEqual(s["nominal"]["rmse_db"],ac.diagnose(lumi)["summary"]["rmse_db"],places=12)

    def test_errors(self):
        d = ac.example()
        for kwargs in ({"probe":-1},{"probe":"fake"},{"probe":99},{"crossover":None},
                       {"crossover":{"vary":{}}},{"probe":.5},{"bad":0}):
            with self.assertRaises(ValueError):
                ac.analyze(d,**kwargs)
        for job in ({"ranges":{}},{"seed":1.2},{"samples":1},{"ranges":{"nodes.unknown":[3,6]}},
                    {"ranges":{"drivers.woofer.bl_Tm":[0,8]}},{"ranges":{"drivers.woofer.re_ohm":[0,9]}}):
            with self.assertRaises(ValueError):
                ac.tolerance({**fixture("tolerance"),**job})
