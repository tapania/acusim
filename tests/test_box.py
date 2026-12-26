"""Independent acoustic and geometric checks for the box designer."""

from copy import deepcopy
import json
import math
from pathlib import Path
import re
import subprocess
import sys
import unittest

import acusim
from acusim.box import design_box


class BoxDesign(unittest.TestCase):
    def setUp(self):
        doc = Path("docs/box.md").read_text(encoding="utf-8")
        self.spec = json.loads(re.search(r"```json\n(.*?)\n```", doc, re.S).group(1))

    def test_sealed_half_power_and_inverse(self):
        del self.spec["vented"]
        for qtc in (.50, math.sqrt(.5), .95, 1.3):
            self.spec["sealed"] = dict(qtc=qtc)
            a = design_box(self.spec)["alignment"]
            freq_ratio = a["f3_hz"]/a["fc_hz"]
            power = freq_ratio**4/((1-freq_ratio**2)**2 + (freq_ratio/qtc)**2)
            self.assertAlmostEqual(power, .5)
            if qtc == math.sqrt(.5):
                self.assertAlmostEqual(a["fc_hz"], 79.893883069)
                self.assertAlmostEqual(a["fc_hz"], a["f3_hz"])
                self.assertAlmostEqual(a["net_l"], 9.293184371)
            self.spec["sealed"] = dict(net_l=a["net_l"])
            self.assertAlmostEqual(design_box(self.spec)["alignment"]["qtc"], qtc)

    def test_tuning_and_end_corrections(self):
        before = deepcopy(self.spec)
        report = design_box(self.spec)
        self.assertEqual(self.spec, before)
        d, a = report["design"], report["alignment"]
        self.assertEqual(len(d["ducts"]), 2)
        self.assertAlmostEqual(a["physical_mm"], 154.473646739)
        self.assertAlmostEqual(a["duct_mm"] + 8*22/(3*math.pi), a["physical_mm"] + 32)
        # Compare ideal target with native distributed ducts and radiation.
        del d["sweep"]
        d["hz"] = [40 + i*.05 for i in range(201)]
        def speed(row):
            return abs(complex(*row["drivers"]["woofer"]["velocity_m_s"]))
        rows = acusim.simulate(d)["samples"]
        self.assertAlmostEqual(min(rows, key=speed)["hz"], 45, delta=.3)
        for x, y in zip(rows, acusim.simulate(d, reference=True)["samples"]):
            self.assertAlmostEqual(speed(x), speed(y))
            self.assertAlmostEqual(x["ducts"]["port1"]["peak_m_s"], x["ducts"]["port2"]["peak_m_s"])
        self.spec["vented"]["count"] = 1
        b = design_box(self.spec)["alignment"]
        self.assertAlmostEqual(b["effective_mm"]*2, a["effective_mm"])

    def test_cut_list_and_displacement(self):
        for sealed in (False, True):
            if sealed:
                del self.spec["vented"]
                self.spec["sealed"] = {"net_l": 20}
            report = design_box(self.spec)
            cab = report["cabinet"]
            self.assertEqual(cab["material"], "plywood")
            self.assertEqual(sum(len(x["panels"]) for x in cab["cut_list"]), 6)
            wood = sum(math.prod(x["size_mm"])*len(x["panels"])*18 for x in cab["cut_list"])
            self.assertAlmostEqual(math.prod(cab["outside_mm"])-math.prod(cab["inside_mm"]), wood)
            self.assertAlmostEqual(math.prod(cab["inside_mm"])/1e6, cab["gross_l"])
            ports = 0 if sealed else 2*math.pi*24**2*(154.473646739-18)/1e6
            self.assertAlmostEqual(cab["gross_l"]-ports-1.2, report["design"]["nodes"]["box"])

    def test_invalid_alignments(self):
        for group, key, value in (("vented", "count", 1.5), ("vented", "count", 0),
                                  ("vented", "end_correction_mm", 10), ("vented", "fb_hz", 200),
                                  ("vented", "fb_hz", 20), ("vented", "diameter_mm", -1),
                                  ("cabinet", "displacement_l", -1), ("cabinet", "width_mm", 80),
                                  ("ts", "fs", 4), ("ts", "le_mH", float("inf"))):
            d = deepcopy(self.spec)
            d[group][key] = value
            with self.subTest(key=key, value=value), self.assertRaises(ValueError):
                design_box(d)
        self.spec["sealed"] = {"qtc": .7}
        with self.assertRaises(ValueError):
            design_box(self.spec)
        del self.spec["vented"]
        for request in ({}, {"qtc":.2}, {"net_l":0}, {"qtc":.7, "net_l":20}):
            with self.assertRaises(ValueError):
                design_box({**self.spec, "sealed":request})

    def test_cli_pipeline(self):
        cmd = [sys.executable, "-m", "acusim.box", "-", "--design-only"]
        r = subprocess.run(cmd, input=json.dumps(self.spec), text=True, capture_output=True,
                           check=True, timeout=30)
        self.assertEqual(json.loads(r.stdout), design_box(self.spec)["design"])
        self.assertEqual(acusim.diagnose(json.loads(r.stdout))["summary"]["frequencies"], 301)
