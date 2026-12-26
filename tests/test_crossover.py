import cmath
from copy import deepcopy
import itertools
import json
import math
from pathlib import Path
import subprocess
import unittest

import acusim as ac


EXAMPLE = Path("studies/crossover/two_way.json")


def direct(name="sealed"):
    d = ac.example(name)
    del d["sweep"]
    d.update(hz=[40, 100, 1000, 4000], goal={})
    return dict(design=d, connections={"woofer": ["in", "0"]})


class Crossover(unittest.TestCase):
    def test_wire_and_passive_radiator(self):
        for name in ("sealed", "reflex", "passive"):
            job = direct(name)
            measured = ac.crossover(job)
            ref = ac.simulate(job["design"], reference=True)
            for x, y in zip(measured["samples"], ref["samples"], strict=True):
                self.assertAlmostEqual(complex(*x["fields"][0]["pa"]), complex(*y["fields"][0]["pa"]))
                self.assertAlmostEqual(complex(*x["input"]["z_ohm"]),
                                       complex(*y["drivers"]["woofer"]["z_ohm"]))
                self.assertAlmostEqual(x["watts"], y["watts"])
                for driver in y["drivers"]:
                    self.assertAlmostEqual(x["drivers"][driver]["peak_mm"], y["drivers"][driver]["peak_mm"])
                self.assertEqual(list(x["contributions_pa"]), ["woofer"])

    def test_blocked_cone_load_analytical(self):
        # A sealed rigid rear junction imposes zero cone velocity. The exact
        # electrical load is the coil alone, even at mechanical resonance.
        job = direct()
        job["design"]["nodes"]["box"] = 0
        job.update(source_v_rms=3, source_ohm=.35, connections={"woofer":["bass","0"]},
                   parts={"L":{"from":"in","to":"bass","l_mH":.8,"r_ohm":.22},
                          "C":{"from":"bass","to":"0","c_uF":18,"r_ohm":.07}})
        for row in ac.crossover(job)["samples"]:
            jw = 2j*math.pi*row["hz"]
            coil = 5.8 + .0004*jw
            cap = .07 + 1/(18e-6*jw)
            shunt = 1/(1/coil + 1/cap)
            z = shunt + .22 + .0008*jw
            amp = 3/(.35+z)
            self.assertAlmostEqual(complex(*row["input"]["z_ohm"]), z)
            self.assertAlmostEqual(row["input"]["phase_deg"], math.degrees(cmath.phase(z)))
            self.assertAlmostEqual(complex(*row["input"]["current_a"]), amp)
            self.assertAlmostEqual(complex(*row["nodes_v"]["bass"]), amp*shunt)
            self.assertAlmostEqual(complex(*row["drivers"]["woofer"]["current_a"]), amp*shunt/coil)
            self.assertAlmostEqual(row["parts"]["L"]["watts"], .22*abs(amp)**2)
            self.assertAlmostEqual(row["parts"]["C"]["watts"], .07*abs(amp*shunt/cap)**2)
            self.assertAlmostEqual(row["drivers"]["woofer"]["peak_mm"], 0)

    def test_multiport_shared_chamber(self):
        job = direct()
        d = job["design"]
        d["drivers"]["second"] = {**d["drivers"]["woofer"], "front":"second", "re_ohm":4}
        d["nodes"]["second"] = 0
        d["outlets"]["second"] = dict(area_cm2=80, xyz_mm=[0, 100, 0])
        job.update(source_ohm=.1, parts={"L":{"from":"in","to":"mid","l_mH":.45}})
        job["connections"] = dict(woofer=["mid","0"], second=["in","mid"])
        for row in ac.crossover(job)["samples"]:
            # Replay complex terminal voltages through the independent augmented solver.
            x = deepcopy(d)
            f = row["hz"]
            x["hz"] = [f]
            for name, driver in x["drivers"].items():
                v = complex(*row["drivers"][name]["voltage_v"])
                driver.update(volts=abs(v), delay_ms=(-cmath.phase(v)/(2*math.pi) % 1)*1000/f)
            ref = ac.simulate(x, reference=True)["samples"][0]
            self.assertAlmostEqual(complex(*ref["fields"][0]["pa"]), complex(*row["fields"][0]["pa"]))
            for name in x["drivers"]:
                self.assertAlmostEqual(complex(*ref["drivers"][name]["current_a"]),
                                       complex(*row["drivers"][name]["current_a"]))
            self.assertAlmostEqual(complex(*ref["drivers"]["woofer"]["current_a"]),
                                   complex(*row["input"]["current_a"]))

    def test_coherent_vs_energetic(self):
        job = direct()
        d = job["design"]
        d["drivers"]["other"] = {**d["drivers"]["woofer"], "front":"b", "back":"rear"}
        d["nodes"].update(b=0, rear=5)
        d["outlets"]["b"] = d["outlets"]["front"]
        job["connections"]["other"] = ["in", "0"]
        same = ac.crossover(job)
        job["connections"]["other"].reverse()
        reverse = ac.crossover(job)
        for a,b in zip(same["samples"], reverse["samples"], strict=True):
            self.assertAlmostEqual(a["energetic_db"][0], b["energetic_db"][0])
            self.assertAlmostEqual(a["fields"][0]["spl_db"]-a["energetic_db"][0], 10*math.log10(2))
            self.assertLess(b["fields"][0]["spl_db"], -180)

    def test_lumi_loaded_solve(self):
        d = json.loads(Path("studies/lumi/check.acusim.json").read_text())
        job = dict(design=d, connections={"HE":["in","0"], "Split":["0","in"]})
        test = ac.crossover(job)
        for name, driver in d["drivers"].items():
            del driver["sos"], driver["fs_hz"]
            driver.update(volts=2.83 if name=="HE" else -2.83, delay_ms=0)
        ref = ac.simulate(d, reference=True)
        self.assertEqual(test["probes"], ref["probes"])
        for a,b in zip(test["samples"], ref["samples"], strict=True):
            for u,v in zip(a["fields"], b["fields"], strict=True):
                self.assertAlmostEqual(complex(*u["pa"]), complex(*v["pa"]))
            self.assertAlmostEqual(a["ducts"]["port"]["peak_m_s"], b["ducts"]["port"]["peak_m_s"])

    def test_cli_energy_and_pressure_balance(self):
        result = ac.crossover(json.loads(EXAMPLE.read_text()))
        self.assertEqual(result, json.loads(subprocess.check_output(["build/acusim","crossover",EXAMPLE])))
        self.assertTrue(result["summary"]["feasible"])
        self.assertLess(result["summary"]["rmse_db"], .25)
        self.assertAlmostEqual(result["summary"]["min_ohm"]["value"], 5.41645, places=4)
        for s in result["samples"]:
            loss = sum(part["watts"] for part in s["parts"].values())
            self.assertAlmostEqual(s["input"]["watts"], s["watts"]+loss)
            self.assertAlmostEqual(result["source_v_rms"]*s["input"]["current_a"][0],
                                   s["input"]["watts"]+s["input"]["source_loss_w"])
            for i, field in enumerate(s["fields"]):
                total = sum(complex(*v[i]) for v in s["contributions_pa"].values())
                self.assertAlmostEqual(total, complex(*field["pa"]))

    def test_limits_apply_outside_band(self):
        job = direct()
        job["design"]["goal"].update(band_hz=[40,40], max_w=.01, max_litres=4)
        job["design"]["drivers"]["woofer"].update(max_v_rms=.3, max_a_rms=.05, xmax_mm=.01)
        job.update(source_v_rms=3, max_a_rms=.1, min_ohm=50,
                   parts={"C":{"from":"in","to":"0","c_uF":50,"r_ohm":.5,"max_w":.2}})
        s = ac.crossover(job)["summary"]
        self.assertFalse(s["feasible"])
        self.assertEqual(s["in_band"], 1)
        self.assertEqual(set(s["violations"]), {"max_w","max_litres","max_a_rms","min_ohm",
                         "drivers.woofer.max_v_rms","drivers.woofer.max_a_rms","drivers.woofer.peak_mm",
                         "parts.C.max_w"})
        self.assertEqual(s["violations"]["parts.C.max_w"]["hz"], 4000)

    def test_discrete_choices_vs_independent_trials(self):
        job = json.loads(EXAMPLE.read_text())
        d = job["design"]
        del d["sweep"]
        d["hz"] = [420, 510, 900, 1050, 1300, 1630, 2000, 3210, 4900, 6500, 8000, 8500]
        d["goal"]["angle_offsets_db"] = [0, -1]
        job.update(min_ohm=5.5)
        choices = {"parts.L1.l_mH": [1.2, 1.5, 1.8], "parts.C1.c_uF": [18, 22, 27],
                   "parts.R1.r_ohm": [1.2, 1.5, 1.8]}
        winner = ac.crossover(dict(job, vary=choices))
        search = winner["search"]
        self.assertEqual(search["candidates"], 27)
        self.assertEqual(search["rejected"], 0)
        self.assertEqual(search["unit_drive_solves"], 2*len(d["hz"]))
        self.assertEqual(search["initial"]["rmse_db"], ac.crossover(job)["summary"]["rmse_db"])
        trials = []
        for point in itertools.product(*choices.values()):
            q = deepcopy(job)
            for path, value in zip(choices, point):
                _, part, field = path.split(".")
                q["parts"][part][field] = value
            report = ac.crossover(q)
            # Derive the objective directly from raw pressures, independently
            # of the C++ scoring path. Use only feasible choices.
            rows = report["samples"]
            loads = [abs(complex(*s["input"]["z_ohm"])) for s in rows]
            self.assertEqual(report["summary"]["feasible"], min(loads) >= job["min_ohm"])
            if min(loads) < job["min_ohm"]:
                continue
            errors = [(s["fields"][i]["spl_db"] - target)**2
                      for s in rows if 500 <= s["hz"] <= 8000
                      for i,target in enumerate((85,84))]
            trials.append((math.sqrt(sum(errors)/len(errors)), q))
        self.assertTrue(0 < len(trials) < 27)
        rmse, expected = min(trials, key=lambda x: x[0])
        self.assertEqual(expected, search["job"])
        self.assertAlmostEqual(rmse, winner["summary"]["rmse_db"])
        self.assertEqual(winner["samples"], ac.crossover(expected)["samples"])

    def test_discrete_input_guards(self):
        job = json.loads(EXAMPLE.read_text())
        for choices in [{}, None, {"parts.L1.l_mH":[1.2,1.8]}, {"parts.L1.l_mH":[1.5,1.5]},
                        {"parts.R1.r_ohm":[0,1.5]}, {"parts.L1.l_mH":[1.5,1.2]},
                        {"parts.R1.max_w":[1,5]}, {"parts.other.r_ohm":[1,2]},
                        {"parts.R1.r_ohm":[1.5,2], "parts.L1.l_mH":[1.5]+list(range(2,2050))}]:
            with self.subTest(choices=choices), self.assertRaises(ValueError):
                ac.crossover(dict(job, vary=choices))
        d = job.pop("design")
        for fn in (ac.polar, ac.analyze):
            with self.assertRaises(ValueError):
                fn(d, crossover=dict(job, vary={"parts.L1.l_mH":[1.2,1.5]}))

    def test_validation(self):
        part = {"from":"in","to":"0","l_mH":.4}
        invalid = [dict(connections={}), dict(connections={"woofer":["in","in"]}),
                   dict(connections={"woofer":["unknown","0"]}),
                   dict(source_v_rms=None), dict(source_ohm=-1), dict(parts=[]), dict(foo=0),
                   dict(parts={"bad.name":part}), dict(parts={"bad":{**part,"to":"dead"}}),
                   dict(parts={"bad":{**part,"c_uF":10}}), dict(parts={"bad":{**part,"l_mH":0}}),
                   dict(parts={"bad":{**part,"r_ohm":-1}}), dict(parts={"bad":{**part,"bogus":2}})]
        for bad in invalid:
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                ac.crossover({**direct(), **bad})


if __name__ == "__main__":
    unittest.main()
