import csv
import json
import math
from pathlib import Path
import subprocess
import unittest
from concurrent.futures import ThreadPoolExecutor

import acusim as ac


def cli(*args, stdin="", ok=True):
    p = subprocess.run(["build/acusim", *args], input=stdin, text=True,
                       capture_output=True, timeout=30)
    if ok:
        assert p.returncode == 0 and not p.stderr, p.stderr
        return p.stdout
    assert p.returncode == 2 and not p.stdout, (p.returncode, p.stdout, p.stderr)
    return json.loads(p.stderr)["error"]


class Acusim(unittest.TestCase):
    def test_examples(self):
        names = ac.examples()
        self.assertEqual(json.loads(cli("list")), names)
        self.assertEqual(json.loads(cli("schema")), ac.schema())
        self.assertGreaterEqual(len(names), 9)
        for name in names:
            with self.subTest(name=name):
                design = ac.example(name)
                path = Path("examples", name+".json")
                self.assertEqual(design, json.loads(path.read_text()))
                self.assertEqual(ac.validate(design), json.loads(cli("validate", str(path))))
                a = ac.simulate(design, summary=True)
                self.assertEqual(a, json.loads(cli("simulate", "@"+name, "--summary")))
                full = ac.simulate(design)
                b = ac.simulate(design, reference=True)
                self.assertAlmostEqual(a["summary"]["rmse_db"], b["summary"]["rmse_db"], places=7)
                for x, y in zip(full["samples"], b["samples"], strict=True):
                    for left, right in zip(x["fields"], y["fields"], strict=True):
                        self.assertAlmostEqual(complex(*left["pa"]), complex(*right["pa"]), places=7)
                winner = ac.optimize(design)
                self.assertTrue(winner["best"]["feasible"])
                self.assertLess(winner["best"]["rmse_db"], a["summary"]["rmse_db"])
                replay = ac.simulate(winner["design"], reference=True, summary=True)
                self.assertEqual(replay["summary"], winner["best"])

    def test_cli_pipeline(self):
        winner = cli("optimize", "@reflex", "--best")
        rows = list(csv.DictReader(cli("simulate", "-", "--csv", stdin=winner).splitlines()))
        self.assertEqual(len(rows), 121)
        self.assertIn("woofer_z_real_ohm", rows[0])
        self.assertIn("vent_peak_m_s", rows[0])
        self.assertEqual(json.loads(winner), ac.optimize(ac.example("reflex"))["design"])
        self.assertIn("duplicate", cli("validate", "-", stdin='{"nodes":{},"nodes":{}}', ok=False))
        cli("simulate", "@absent", ok=False)
        cli("simulate", "@sealed", "--csv", "--summary", ok=False)

    def test_inputs(self):
        for key, value in (("bad", {}), ("hz", [30]), ("angles_deg", [[0, 94]]),
                           ("threads", 1.5), ("outlets", {"zz": {"area_cm2": 1}}),
                           ("goal", {"vary": {"drivers.woofer.volts": [3, 5]}}),
                           ("goal", {"vary": {"drivers.woofer.bl_Tm": [3, 9]}}),
                           ("goal", {"vary": {"nodes.box": [-1, 8]}}),
                           ("goal", {"angle_offsets_db": [1, 2]}),
                           ("goal", {"curve": [[300, 70], [20, 70]]}),
                           ("bem", {"vertices_mm": []}), ("nodes", {"front": 0})):
            with self.subTest(key=key, value=value), self.assertRaises(ValueError):
                ac.validate({**ac.example(), key: value})
        d = ac.example("cardioid")
        d["bem"]["triangles"].pop()
        with self.assertRaisesRegex(ValueError, "closed"):
            ac.validate(d)
        d = ac.example()
        d["drivers"]["woofer"]["rms_Ns_m"] = float("nan")
        with self.assertRaises(ValueError):
            ac.validate(d)

    def test_scaling(self):
        d = ac.example()
        d.pop("goal")
        d.pop("sweep")
        d["hz"] = [55, 80, 132]
        a = ac.simulate(d)["samples"]
        d["drivers"]["woofer"]["volts"] *= -2
        b = ac.simulate(d)["samples"]
        for x, y in zip(a, b):
            self.assertAlmostEqual(y["watts"], 4*x["watts"])
            self.assertAlmostEqual(complex(*y["fields"][0]["pa"]), -2*complex(*x["fields"][0]["pa"]))
            self.assertAlmostEqual(y["fields"][0]["spl_db"]-x["fields"][0]["spl_db"], 20*math.log10(2))
        d["drivers"]["woofer"]["volts"] = 0
        z = ac.simulate(d)["samples"][0]
        self.assertIsNone(z["drivers"]["woofer"]["z_ohm"])
        self.assertEqual(z["fields"][0]["spl_db"], -300)

    def test_limits(self):
        d = ac.example("reflex")
        d["drivers"]["woofer"]["xmax_mm"] = 0.001
        self.assertFalse(ac.optimize(d)["best"]["feasible"])
        self.assertIn("feasible", cli("optimize", "-", "--best", stdin=json.dumps(d), ok=False))
        del d["drivers"]["woofer"]["xmax_mm"]
        d["goal"]["max_litres"] = 6
        m = ac.simulate(d, summary=True)["summary"]
        self.assertAlmostEqual(m["air_litres"], 5 + 14*90/10000)
        best = ac.optimize(d)["best"]
        self.assertTrue(best["feasible"])
        self.assertLessEqual(best["air_litres"], 6)
        d["goal"]["max_duct_m_s"] = 0.0001
        self.assertFalse(ac.simulate(d, summary=True)["summary"]["feasible"])

    def test_curve_target(self):
        d = ac.example()
        d.pop("sweep")
        d["hz"] = [50, 100, 200, 400, 800]
        d["goal"] = {"curve": [[100, 80], [400, 90]]}
        r = ac.simulate(d)
        expected = [80, 80, 85, 90, 90]
        self.assertAlmostEqual(r["summary"]["rmse_db"], math.sqrt(sum(
            (v["fields"][0]["spl_db"]-target)**2 for v, target in zip(r["samples"], expected))/5))

    def test_reentrant_and_seeded(self):
        d = ac.example("two_way")
        d["goal"].update(seed=50, budget=64)
        single = ac.optimize(d)
        d["threads"] = 3
        with ThreadPoolExecutor(2) as pool:
            for result in pool.map(ac.optimize, [d, d]):
                self.assertEqual(single["best"], result["best"])
                self.assertEqual(single["values"], result["values"])
                self.assertGreater(result["search"]["unit_drive_solves"], 0)

    def test_directivity(self):
        project = ac.example("cardioid")
        r = ac.optimize(project)
        self.assertEqual(r["search"]["bem_solves"], 11)
        self.assertEqual(r["search"]["unit_drive_solves"], 22)
        self.assertLess(r["best"]["rmse_db"], 2.0)
        project = r["design"]
        del project["sweep"]
        project["hz"] = [98, 111, 125, 143, 169, 185, 203]
        for s in ac.simulate(project)["samples"]:
            front, rear = s["fields"][:2]
            self.assertGreater(front["spl_db"]-rear["spl_db"], 13.5)


if __name__ == "__main__":
    unittest.main()
