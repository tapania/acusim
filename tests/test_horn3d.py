import json
import math
import unittest
from copy import deepcopy
from importlib.util import module_from_spec, spec_from_file_location

import acusim as ac
from acusim.design import horn3d_profile
from test_api import cli


def fixture(shell=0, cells=4, offset=(0, 0)):
    d = ac.example("horn3d")
    d["hz"] = [900, 2100]
    d["horn3d"] = horn3d_profile(
        "conical", 50, (150, 80), 120, cells=cells, segments=8, offset_mm=offset, shell_mm=shell
    )
    d["angles_deg"] = [[0, 0], [35, 0], [-35, 0], [0, 35], [0, -35], [180, 0]]
    return d


class Horn3D(unittest.TestCase):
    def test_symmetric_reduction(self):
        for shell in (0, 6):
            d = fixture(shell)
            a = ac.simulate(d)
            d["horn3d"]["symmetry"] = 0
            b = ac.simulate(d)
            self.assertEqual(a["horn"]["unknowns"] * 4, b["horn"]["unknowns"])
            for x, y in zip(a["samples"], b["samples"], strict=True):
                pa = [complex(*row["pa"]) for row in x["fields"]]
                self.assertAlmostEqual(pa[1], pa[2])
                self.assertAlmostEqual(pa[3], pa[4])
                self.assertNotAlmostEqual(pa[1], pa[3])
                self.assertEqual(abs(pa[5]) > 0, shell > 0)
                for f, g in zip(x["fields"], y["fields"], strict=True):
                    self.assertAlmostEqual(complex(*f["pa"]), complex(*g["pa"]), places=9)
                self.assertAlmostEqual(
                    complex(*x["horn"]["z_normalized"]),
                    complex(*y["horn"]["z_normalized"]),
                    places=9,
                )

    def test_asymmetric_and_steered(self):
        d = fixture(offset=(7, -4))
        a = ac.simulate(d)
        self.assertEqual(a["horn"]["reflections"], 0)
        f = a["samples"][-1]["fields"]
        self.assertGreater(abs(f[1]["spl_db"] - f[2]["spl_db"]), 0.3)
        self.assertGreater(abs(f[3]["spl_db"] - f[4]["spl_db"]), 0.1)
        mirror = ac.simulate(fixture(offset=(-7, -4)))
        for x, y in zip(a["samples"], mirror["samples"], strict=True):
            for i, j in [(0, 0), (1, 2), (3, 3)]:
                self.assertAlmostEqual(
                    complex(*x["fields"][i]["pa"]), complex(*y["fields"][j]["pa"])
                )

    def test_trace_and_mesh_replay(self):
        for shell in (0, 6):
            d = fixture(shell)
            d["horn3d"]["trace"] = 1
            surf = ac.horn_mesh(d)
            self.assertEqual(surf, json.loads(cli("horn-mesh", "-", stdin=json.dumps(d))))
            self.assertEqual(
                {f[3] for f in surf["triangles"]}, {-1, 0, 1, 2} if shell else {-1, 0, 1}
            )
            r = ac.simulate(d)
            b = ac.simulate(dict(d, horn3d=surf))
            for x, y in zip(r["samples"], b["samples"], strict=True):
                self.assertAlmostEqual(x["fields"][0]["spl_db"], y["fields"][0]["spl_db"])
                self.assertEqual(len(x["horn"]["surface_pa"]), len(surf["triangles"]))
                self.assertEqual(
                    len(x["horn"]["mouth_velocity_ratio"]),
                    sum(t[3] == 1 for t in surf["triangles"]),
                )
                u = complex(*x["outlets_m3_s"]["throat"])
                z = complex(*x["horn"]["z_pa_s_m3"])
                self.assertAlmostEqual(complex(*x["nodes_pa"]["throat"]), u * z)
                self.assertGreater(x["horn"]["radiated_w"], 0)

    def test_power_and_limits(self):
        for shell in (0, 6):
            d = fixture(shell, cells=6)
            d["hz"] = [1500, 2500]
            cut = ac.polar(d, sphere_order=16, step_deg=2)
            high = cut["samples"][-1]
            self.assertGreater(
                high["vertical_beamwidth_deg"] - high["horizontal_beamwidth_deg"], 40
            )
            self.assertLess(abs(high["power_error_fraction"]), 0.025)
            d["goal"] = {"max_duct_m_s": 0.001}
            self.assertTrue(ac.diagnose(d)["diagnostics"]["throat_peak_m_s"]["exceeded"])
            self.assertFalse(ac.simulate(d)["summary"]["feasible"])
            c = ac.crossover({"design": d, "connections": {"mid": ["in", "0"]}})
            self.assertFalse(c["summary"]["feasible"])
            self.assertAlmostEqual(c["samples"][-1]["horn"]["radiated_w"], high["throat_power_w"])

    def test_input_checks_and_probes(self):
        d = fixture()
        del d["angles_deg"]
        d["points_mm"] = [[0, 0, -70], [0, 0, 125], [100, 100, 1000]]
        self.assertEqual(len(ac.simulate(d)["samples"][0]["fields"]), 3)
        for pos in [[0, 0, 0], [1000, 0, -70]]:
            with self.assertRaises(ValueError):
                ac.validate(dict(d, points_mm=[pos]))
        with self.assertRaises(ValueError):
            ac.validate(dict(d, horn=ac.example("horn")["horn"]))
        for spec in [
            {"cells": 3},
            {"shell_mm": -1},
            {"sections_mm": [[0, 50, 50], [0, 55, 55]]},
            {"sections_mm": [[0, 50, 50], [2, 50, 50, 1, 2]]},
            {"sections_mm": [[0, 75, 50], [80, 55, 55]]},
            {"vertices_mm": [[0, 0, 0]] * 4},
            {"sections_mm": [[0, 50, 50], [5, 65, 55, 0.8]]},
        ]:
            with self.assertRaises(ValueError):
                ac.validate(dict(d, horn3d={**d["horn3d"], **spec}))
        mesh = ac.horn_mesh(d)
        for k, v in [(0, -1), (0, 9999), (3, 3)]:
            bad = deepcopy(mesh)
            bad["triangles"][0][k] = v
            with self.assertRaises(ValueError):
                ac.validate(dict(d, horn3d=bad))
        with self.assertRaises(ValueError):
            ac.horn_mesh(ac.example("horn"))

    def test_exponential_against_radial_fem(self):
        spec = spec_from_file_location("post", "studies/horn3d/round_check.py")
        study = module_from_spec(spec)
        spec.loader.exec_module(study)
        # Compare on the same axial grid to isolate 3D discretization.
        d = study.project("exponential", 8, 18)
        d["hz"] = [ka * 343 / (math.tau * 0.271) for ka in (1, 1.5, 2, 3, 4, 5, 7, 9, 10)]
        d["threads"] = 2
        samples = ac.simulate(d)["samples"]
        profile = d.pop("horn3d")
        d["horn"] = {
            "wall_mm": [[z, w / 2] for z, w, _ in profile["sections_mm"]],
            "modes": 18,
            "elements": 128,
        }
        control = ac.simulate(d)["samples"]
        squared = 0
        for a, b in zip(samples, control, strict=True):
            za = complex(*a["horn"]["z_normalized"])
            zb = complex(*b["horn"]["z_normalized"])
            squared += abs(za - zb) ** 2
        self.assertLess(math.sqrt(squared / len(samples)), 0.05)

    def test_measured_loading(self):
        spec = spec_from_file_location("post", "studies/horn3d/round_check.py")
        study = module_from_spec(spec)
        spec.loader.exec_module(study)
        # A small grid keeps the check quick. validate.py uses a finer grid.
        for profile, limit in (("exponential", 0.21), ("tractrix", 0.32)):
            data = study.loading(profile, 6, 14)
            self.assertEqual(len(data), 35)
            self.assertLess(math.sqrt(sum(r["impedance_error"] ** 2 for r in data) / 35), limit)
            self.assertLess(max(abs(r["shape_error_db"]) for r in data), 2.6)

    def test_measured_horns(self):
        spec = spec_from_file_location("keele", "studies/horn3d/measure.py")
        m = module_from_spec(spec)
        spec.loader.exec_module(m)
        m.DATA = m.DATA[1:6:2]  # independent HR beamwidth checks at 400, 630, 1000 Hz
        for model in m.MODELS:
            _, rows = m.measure(model, 8, 16)
            for axis, limit in (("h", 14), ("v", 22)):
                errors = [row[axis] - row[axis + "_ref"] for row in rows]
                self.assertLess(math.sqrt(sum(e * e for e in errors) / len(rows)), limit)
