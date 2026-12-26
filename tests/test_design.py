import json
import math
from pathlib import Path
import re
import unittest

import acusim
from acusim.design import add_cabinet, add_line, cabinet_mesh, piston_mass_g, ts_driver


class Builders(unittest.TestCase):
    def test_driver_roundtrip(self):
        air = 2*piston_mass_g(100)
        specs = dict(fs_hz=52, qes=.44, qms=4.2, vas_l=10.4, re_ohm=5.8, sd_cm2=100)
        d = ts_driver("front", "rear", air_mass_g=air, **specs)
        mms = (d["mmd_g"]+air)*.001
        cms = d["cms_mm_N"]*.001
        w = 1/math.sqrt(mms*cms)
        self.assertAlmostEqual(w/math.tau, 52)
        self.assertAlmostEqual(w*mms*5.8/d["bl_Tm"]**2, .44)
        self.assertAlmostEqual(w*mms/d["rms_Ns_m"], 4.2)
        self.assertAlmostEqual(1.204 * 343**2 * (.01)**2 * cms * 1000, 10.4)
        self.assertAlmostEqual(piston_mass_g(math.pi*100), 1000*(8/3)*1.204*.1**3)
        with self.assertRaises(ValueError):
            ts_driver("front", "rear", air_mass_g=500, **specs)
        with self.assertRaises(TypeError):
            ts_driver("front", "rear", **specs)

    def test_polyline_preserves_endpoints_and_rejects_collisions(self):
        project = {"nodes": {"box": 3.2}}
        args = ["a", "box", "mouth", [(0, 0, 0), (300, 0, 400), (300, 0, 50)], [10, 10, 40]]
        self.assertEqual(add_line(project, *args), ["box", "a_n1", "mouth"])
        self.assertEqual(project["nodes"], {"box": 3.2, "a_n1": 0, "mouth": 0})
        self.assertEqual(project["ducts"]["a_0"]["length_mm"], 500)
        self.assertNotIn("end_cm2", project["ducts"]["a_0"])
        self.assertEqual(project["ducts"]["a_1"]["end_cm2"], 40)
        before = json.dumps(project)
        with self.assertRaises(ValueError):
            add_line(project, *args)
        with self.assertRaises(ValueError):
            add_line(project, "b", "box", "tap", [(0,0,0)]*2, [10, 10])
        self.assertEqual(before, json.dumps(project))

    def test_cabinet_edges_orientation_area(self):
        spec = {"a": ("-z", 0, 0, 1, 2), "b": ("+x", 1, 0, 2, 4)}
        project = {"nodes": {"a": 0, "b": 0}}
        add_cabinet(project, (100, 150, 200), (2, 3, 4), spec)
        mesh = project["bem"]
        self.assertEqual(mesh["sources"], ["a", "b"])
        self.assertEqual(project["outlets"]["a"]["area_cm2"], 50)
        self.assertEqual(project["outlets"]["b"]["area_cm2"], 200)
        edges = set()
        for i, j, k, _ in mesh["triangles"]:
            a, b, c = [mesh["vertices_mm"][v] for v in (i, j, k)]
            volume6 = sum(a[x]*(b[x-2]*c[x-1]-b[x-1]*c[x-2]) for x in range(3))
            self.assertGreater(volume6, 0)
            edges.update(((i, j), (j, k), (k, i)))
        self.assertEqual(len(edges), 3*len(mesh["triangles"]))
        self.assertEqual(edges, {(j, i) for i, j in edges})
        with self.assertRaises(ValueError):
            cabinet_mesh((100, 150, 200), (2, 3, 4), dict(spec, c=spec["a"]))
        with self.assertRaises(ValueError):
            cabinet_mesh((100, 150, 200), (20, 20, 20), spec)

    def test_builder_examples(self):
        docs = Path(__file__).resolve().parents[1] / "docs" / "builders.md"
        examples = re.findall(r"```python\n(.*?)\n```", docs.read_text(encoding="utf-8"), re.DOTALL)
        self.assertEqual(len(examples), 2)
        for example in examples:
            scope = {"print": lambda result: self.assertIsInstance(result, dict)}
            exec(example, scope)
            acusim.validate(json.loads(json.dumps(scope["project"], allow_nan=False)))
