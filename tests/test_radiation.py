"""Conservation checks across the agent-facing radiation backends."""

import json
import math
import unittest
from copy import deepcopy

import acusim as ac
from test_api import cli


def fixture(name):
    d = ac.example(name)
    d.pop("sweep", None)
    d.update(hz=[40, 100, 800, 2300], goal={})
    return d


class Radiation(unittest.TestCase):
    def test_reflex_power(self):
        d = fixture("reflex")
        solo = ac.simulate(d)
        self.assertEqual(ac.simulate(dict(d, piston_coupling="independent")), solo)
        d["piston_coupling"] = "mutual"
        result = ac.simulate(d)
        self.assertEqual(result["radiation"], "coupled_pistons")
        self.assertEqual(result, json.loads(cli("simulate", "-", stdin=json.dumps(d))))
        self.assertNotEqual(result["samples"][0]["watts"], solo["samples"][0]["watts"])
        a = ac.polar(d, sphere_order=32)
        b = ac.polar(d, sphere_order=32, crossover={"connections": {"woofer": ["in", "0"]}})
        for row, x, y in zip(result["samples"], a["samples"], b["samples"], strict=True):
            flux = sum(
                (complex(*row["nodes_pa"][key]) * complex(*flow).conjugate()).real
                for key, flow in row["outlets_m3_s"].items()
            )
            self.assertAlmostEqual(flux / x["boundary_power_w"], 1, places=10)
            self.assertLess(abs(x["power_error_fraction"]), 1e-8)
            self.assertAlmostEqual(x["sound_power_w"], y["sound_power_w"])

    def test_touching_and_invalid_disks(self):
        d = fixture("passive")
        r = sum(math.sqrt(v["area_cm2"] / math.pi) * 10 for v in d["outlets"].values())
        d["outlets"]["pr"]["xyz_mm"][1] = r
        for row in ac.polar(d, sphere_order=32)["samples"]:
            self.assertLess(abs(row["power_error_fraction"]), 1e-8)
        for xyz in [[0, 0, 0], [0, r - 0.01, 0], [0, r, 1]]:
            bad = deepcopy(d)
            bad["outlets"]["pr"]["xyz_mm"] = xyz
            with self.assertRaises(ValueError):
                ac.validate(bad)
        for name in ["sealed", "horn", "horn3d", "cabinet"]:
            with self.assertRaises(ValueError):
                ac.validate(dict(fixture(name), piston_coupling="mutual"))

    def test_round_mouth(self):
        d = fixture("horn")
        d.pop("angles_deg")
        d["points_mm"] = [[0, 0, 0.1], [70, 0, 0.1], [0, 70, 0.1], [100.01, 0, 0]]
        for row in ac.simulate(d)["samples"]:
            fields = row["fields"]
            self.assertEqual(fields[1], fields[2])
            self.assertTrue(all(math.isfinite(x["spl_db"]) for x in fields))

    def test_power_checks(self):
        for name in ["sealed", "horn", "cabinet"]:
            d = fixture(name)
            d["hz"] = [125]
            sample = ac.polar(d, sphere_order=24)["samples"][0]
            self.assertLess(
                abs(sample["power_error_fraction"]), 0.04 if name == "cabinet" else 1e-8
            )

    def test_preflight_matches_solved_geometry(self):
        for name, key in [("horn", "horn"), ("horn3d", "horn"), ("cabinet", "mesh")]:
            d = fixture(name)
            d["hz"] = [125]
            preflight = ac.validate(d)
            self.assertEqual(preflight[key], ac.simulate(d, summary=True)[key])
            if "max_edge_m" in preflight[key]:
                screen = preflight[key]["six_elements_hz"]
                self.assertAlmostEqual(screen * 6 * preflight[key]["max_edge_m"], 343)
                d["hz"] = [1.01 * screen]
                self.assertTrue(any("six elements" in s for s in ac.validate(d)["warnings"]))
