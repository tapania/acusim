import csv
import json
import math
import unittest
from copy import deepcopy
from importlib.util import module_from_spec, spec_from_file_location

import acusim as ac
from acusim.design import horn_profile
from test_api import cli


def fixture():
    d = ac.example("horn")
    del d["sweep"]
    d.update(hz=[500, 1500, 5000], goal={})
    return d


class Horn(unittest.TestCase):
    def test_driver_load_and_power(self):
        d = fixture()
        d["angles_deg"] = [[0, 0], [35, 0], [0, 35], [180, 0]]
        sim = ac.simulate(d)
        self.assertEqual(sim["radiation"], "axisymmetric_horn")
        self.assertAlmostEqual(
            sim["summary"]["air_litres"],
            0.35 + math.pi * 0.175 * (0.025**2 + 0.025 * 0.1 + 0.1**2) * 1000 / 3,
        )
        cuts = ac.polar(d, step_deg=2, sphere_order=32)
        for r, q in zip(sim["samples"], cuts["samples"], strict=True):
            h = r["horn"]
            self.assertLess(h["normalized_power_error"], 1e-10)
            self.assertLess(abs(complex(*h["reflection"])), 1)
            self.assertEqual(len(h["mouth_velocity_ratio"]), 10)
            u = complex(*r["outlets_m3_s"]["throat"])
            z = complex(*h["z_pa_s_m3"])
            self.assertAlmostEqual(complex(*r["nodes_pa"]["throat"]), u * z)
            self.assertAlmostEqual(h["radiated_w"], q["sound_power_w"], places=8)
            self.assertAlmostEqual(h["radiated_w"], z.real * abs(u) ** 2)
            self.assertEqual(r["fields"][1], r["fields"][2])
            self.assertEqual(complex(*r["fields"][3]["pa"]), 0)
            # Sum mechanical, electrical and radiated power.
            m = r["drivers"]["mid"]
            loss = (
                5.6 * abs(complex(*m["current_a"])) ** 2
                + 0.65 * abs(complex(*m["velocity_m_s"])) ** 2
            )
            self.assertAlmostEqual(r["watts"], loss + h["radiated_w"], places=9)
        rows = list(csv.DictReader(cli("simulate", "-", "--csv", stdin=json.dumps(d)).splitlines()))
        self.assertAlmostEqual(
            float(rows[0]["horn_radiated_w"]), sim["samples"][0]["horn"]["radiated_w"]
        )

    def test_profiles(self):
        for kind in ("conical", "exponential", "tractrix", "oblate_spheroid"):
            d = fixture()
            d["horn"] = horn_profile(kind, 25, 100, 175)
            r = ac.simulate(d)
            self.assertGreaterEqual(r["horn"]["modes"], 9)
            self.assertAlmostEqual(r["horn"]["mouth_area_cm2"], math.pi * 100)
            self.assertEqual(d["horn"]["wall_mm"][-1], [175, 100])
        h = horn_profile("tractrix", 25.4, 271)
        self.assertAlmostEqual(h["wall_mm"][-1][0], 559, delta=1)
        for args in [
            ("oops", 25, 100, 100),
            ("tractrix", 10, 10),
            ("conical", 25, 100),
            ("exponential", -1, 50, 100),
        ]:
            with self.assertRaises(ValueError):
                horn_profile(*args)

    def test_validation(self):
        d = fixture()
        for change in [
            dict(horn=dict(wall_mm=[])),
            dict(horn=dict(wall_mm=[[0, 25], [0, 60]])),
            dict(horn=dict(wall_mm=[[0, 25], [1, 0]])),
            dict(horn=dict(wall_mm=[[0, 20], [100, 100]])),
            dict(horn=dict(wall_mm=[[1, 25], [100, 100]])),
            dict(horn=dict(wall_mm=[[0, 25], [100, 100]], modes=29)),
            dict(hz=[50000]),
            dict(outlets={"throat": {"area_cm2": 19.635, "xyz_mm": [0, 0, 1]}}),
            dict(outlets={"throat": {"area_cm2": 19.635}, "rear": {"area_cm2": 5}}),
            dict(bem=ac.example("cardioid")["bem"]),
        ]:
            with self.subTest(change=change), self.assertRaises(ValueError):
                ac.validate({**d, **change})
        del d["angles_deg"]
        for xyz in [[100, 0, 0], [0, 0, -200]]:
            with self.assertRaises(ValueError):
                ac.validate(dict(d, points_mm=[xyz]))
        self.assertTrue(ac.validate(dict(d, points_mm=[[0, 0, 200]]))["valid"])

    def test_limits_and_search(self):
        d = fixture()
        d["goal"] = {"max_duct_m_s": 0.05}
        self.assertFalse(ac.simulate(d)["summary"]["feasible"])
        self.assertTrue(ac.diagnose(d)["diagnostics"]["throat_peak_m_s"]["exceeded"])
        self.assertEqual(ac.analyze(d)["sweep_limit"]["constraint"], "horn.throat_peak_m_s")
        circuit = ac.crossover(dict(design=d, connections={"mid": ["in", "0"]}))
        self.assertFalse(circuit["summary"]["feasible"])
        for x, y in zip(circuit["samples"], ac.simulate(d)["samples"], strict=True):
            self.assertAlmostEqual(x["horn"]["radiated_w"], y["horn"]["radiated_w"])
        d["goal"].update(vary={"drivers.mid.volts": [0.1, 3]}, budget=32)
        win = ac.optimize(d)
        self.assertTrue(win["best"]["feasible"])
        self.assertAlmostEqual(
            ac.simulate(win["design"])["summary"]["rmse_db"], win["best"]["rmse_db"]
        )
        p = deepcopy(d)
        p["threads"] = 1
        self.assertEqual(ac.simulate(d), ac.simulate(p))

    def test_external_benchmarks(self):
        spec = spec_from_file_location("horn_replication", "studies/horn/replicate.py")
        module = module_from_spec(spec)
        spec.loader.exec_module(module)
        rows = module.cone(12, 80, None)
        for name in ("exponential", "tractrix"):
            rows.extend(module.post(name, 18, 128, 80, None))
        metrics = module.summary(rows)
        self.assertEqual(metrics["all polar"]["n"], 144)
        for metric, limit in [
            ("all polar", 1.0),
            ("cone axis", 0.15),
            ("cone polar", 0.45),
            ("exponential impedance", 0.04),
            ("tractrix impedance", 0.095),
            ("exponential relative", 0.6),
            ("tractrix relative", 0.65),
        ]:
            self.assertLess(metrics[metric]["rms"], limit, metric)
        self.assertLess(metrics["all polar"]["worst"], 3.4)
