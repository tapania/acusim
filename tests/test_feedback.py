import cmath
import csv
import json
import math
from pathlib import Path
import unittest

import acusim as ac
from acusim.compare import compare
from test_api import cli


def short(name="sealed"):
    d = ac.example(name)
    del d["sweep"]
    d.update(hz=[30, 60, 120, 240], goal={"target_db": 83})
    return d


class Feedback(unittest.TestCase):
    def test_scoring_band_does_not_hide_overload(self):
        d = short("reflex")
        d["goal"].update(band_hz=[120, 240], max_peak_mm=1, max_w=4)
        r = ac.diagnose(d)
        self.assertEqual(r, json.loads(cli("diagnose", "-", stdin=json.dumps(d))))
        self.assertFalse(r["summary"]["feasible"])
        self.assertEqual(r["summary"]["in_band"], 2)
        stats = r["diagnostics"]
        peak = stats["drivers"]["woofer"]["peak_mm"]
        self.assertEqual(peak["hz"], 30)
        self.assertTrue(peak["exceeded"])
        self.assertAlmostEqual(peak["margin_db"], -20*math.log10(peak["value"]))
        self.assertAlmostEqual(stats["total_w"]["margin_db"], 10*math.log10(4/r["summary"]["max_w"]))
        d["hz"] = d["hz"][2:]
        a = ac.simulate(d)["summary"]
        self.assertTrue(a["feasible"])
        self.assertEqual(r["summary"]["rmse_db"], a["rmse_db"])
        d["goal"]["band_hz"] = [125, 190]
        with self.assertRaises(ValueError):
            ac.validate(d)

    def test_digital_drive_and_limits(self):
        d = short()
        ref = ac.simulate(d)["samples"]
        driver = d["drivers"]["woofer"]
        driver.update(fs_hz=48000, sos=[[0, .5, 0, 1, 0, 0]], max_v_rms=1, max_a_rms=.01)
        rows = ac.simulate(d)["samples"]
        for a, b in zip(ref, rows, strict=True):
            ratio = .5*cmath.exp(-2j*math.pi*b["hz"]/48000)
            self.assertAlmostEqual(complex(*b["fields"][0]["pa"]), ratio*complex(*a["fields"][0]["pa"]))
            self.assertAlmostEqual(complex(*b["drivers"]["woofer"]["voltage_v"]), ratio*driver["volts"])
        diag = ac.diagnose(d)
        self.assertFalse(diag["summary"]["feasible"])
        for metric in ("rms_v", "rms_a"):
            self.assertTrue(diag["diagnostics"]["drivers"]["woofer"][metric]["exceeded"])
        for bad in (dict(fs_hz=480), dict(filter="lowpass2", cutoff_hz=120),
                    dict(sos=[[1, 0, 0, 1, -1, 0]]), dict(sos=[[1, 0, 0, 1, 0, 1.02]]),
                    dict(sos=[[1, 0, 0, 2, 0, 0]])):
            d["drivers"]["woofer"] = {**driver, **bad}
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                ac.validate(d)

    def test_known_load(self):
        d = short()
        # A purely resistive radiation load adds Sd**2 R to mechanical damping.
        samples = [dict(hz=f, z=[[15000, 0]], h=[[1, 2]]) for f in d["hz"]]
        d["boundary"] = dict(sources=["front"], probes=["mic"], samples=samples)
        for row in ac.simulate(d)["samples"]:
            jw = 2j*math.pi*row["hz"]
            mech = 1.1 + .012*jw + 1/(.0008*jw) + .008**2*(15000 + 1.204*343**2/(.005*jw))
            v = 6.5*2.83/((5.8 + .0004*jw)*mech + 6.5**2)
            self.assertAlmostEqual(complex(*row["drivers"]["woofer"]["velocity_m_s"]), v)
            self.assertAlmostEqual(complex(*row["fields"][0]["pa"]), (1+2j)*.008*v)

    def test_imported_coupling_and_order(self):
        d = short("reflex")
        for outlet in d["outlets"].values():
            outlet.pop("xyz_mm")
        z = [[20000, 40], [1300, 2], [1300, 2], [14000, 20]]
        h = [[1, 2], [-3, 5]]
        samples = [dict(hz=f, z=z, h=h) for f in d["hz"]]
        d["boundary"] = dict(sources=["port", "front"], probes=["mic"], samples=samples, volume_l=1.2)
        result = ac.simulate(d)
        self.assertAlmostEqual(result["summary"]["air_litres"], 6.326)
        for row in result["samples"]:
            u, v = (complex(*row["outlets_m3_s"][k]) for k in ("port", "front"))
            self.assertAlmostEqual(complex(*row["nodes_pa"]["front"]), (1300+2j)*u+(14000+20j)*v)
            self.assertAlmostEqual(complex(*row["fields"][0]["pa"]), (1+2j)*u+(-3+5j)*v)
        z.reverse()
        h.reverse()
        d["boundary"]["sources"].reverse()
        self.assertEqual(ac.simulate(d), result)
        for bad in (dict(sources=["port"]*2), dict(probes=["q,q"]), dict(probes=["a","b"]),
                    dict(samples=[{**a, "hz":55} for a in samples])):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                ac.validate({**d, "boundary": {**d["boundary"], **bad}})

    def test_lumi_check_mesh(self):
        path = Path("studies/lumi/check.acusim.json")
        d = json.loads(path.read_text())
        r = ac.diagnose(d)
        self.assertEqual(r["summary"]["frequencies"], 24)
        self.assertAlmostEqual(r["summary"]["min_db"], 81.06655, places=4)
        rows = list(csv.DictReader(cli("simulate", str(path), "--csv").splitlines()))
        self.assertEqual(len(rows), 24*11)
        self.assertEqual(rows[1]["probe"], "axis_2m")
        d["goal"].update(vary={"drivers.HE.volts":[6, 12]}, budget=24)
        winner = ac.optimize(d)
        self.assertEqual(winner["search"]["unit_drive_solves"], 48)
        self.assertEqual(winner["best"], ac.simulate(winner["design"], reference=True)["summary"])

    def test_measurement_trace(self):
        d = short()
        spl = [x["fields"][0]["spl_db"] for x in ac.simulate(d)["samples"]]
        trace = [(10, 0), (30, spl[0]-28), (math.sqrt(30*60), (spl[0]+spl[1])/2-28),
                 (240, spl[3]-28), (250, 0)]
        result = compare(d, trace, trim_db=-30)
        self.assertEqual(result["excluded"], 2)
        self.assertAlmostEqual(result["absolute_rmse_db"], 2)
        self.assertAlmostEqual(result["mean_offset_db"], 2)
        self.assertAlmostEqual(result["shape_rmse_db"], 0)
        for bad in (trace[:2], trace[::-1], [(30, 0), (30, 1)], [(30, float("nan"))]):
            with self.assertRaises(ValueError):
                compare(d, bad)
