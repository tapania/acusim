import json
import math
from pathlib import Path
import unittest

import acusim as ac
from test_api import cli


def design(*hz, name="sealed"):
    d = ac.example(name)
    d.pop("sweep", None)
    d["hz"] = hz
    return d


def averaged_db(values):
    return 10*math.log10(sum(10**(x/10) for x in values)/len(values))


def jinc(x):
    # Independent series for 2 J1(x) / x at moderate arguments.
    return math.fsum((-x*x/4)**k/(math.factorial(k)*math.factorial(k+1))
                     for k in range(32))


def imported(step=5):
    d = design(200)
    names = [f"theta{abs(a)}" for a in range(-180, 181, step)]
    h = [[1., 0.] for _ in range(180//step+1)]
    d["boundary"] = dict(sources=["front"], probes=names[180//step:],
                         samples=[dict(hz=200, z=[[15000, 0]], h=h)])
    return d, dict(step_deg=step, horizontal_probes=names, vertical_probes=names)


class Polar(unittest.TestCase):
    def test_piston_power_and_coverage(self):
        ka = 3.2
        f = ka*343/(2*math.sqrt(math.pi*.008))
        d = design(1, f)
        report = ac.polar(d, step_deg=1, sphere_order=16)
        low, high = report["samples"]
        self.assertAlmostEqual(low["axial_di_db"], 10*math.log10(2), places=5)
        self.assertEqual(low["horizontal_beamwidth_deg"], 180)
        self.assertIsNone(low["front_to_back_db"])
        # Integrated far-field power equals the exact piston radiation resistance
        # times the squared RMS volume velocity.
        flow = complex(*ac.simulate(d)["samples"][1]["outlets_m3_s"]["front"])
        resistance = 1.204*343/.008*(1-jinc(2*ka))
        self.assertAlmostEqual(high["sound_power_w"]/(resistance*abs(flow)**2), 1, places=10)
        self.assertAlmostEqual(high["axial_di_db"], 10*math.log10(ka**2/(1-jinc(2*ka))), places=9)
        for key in ("horizontal_norm_db", "vertical_norm_db"):
            self.assertAlmostEqual(high[key][180+30], 20*math.log10(jinc(ka*.5)), places=9)
        left, right = 0, 90
        for _ in range(50):
            angle = (left+right)/2
            if jinc(ka*math.sin(math.radians(angle))) > 10**(-6/20):
                left = angle
            else:
                right = angle
        self.assertAlmostEqual(high["horizontal_beamwidth_deg"], 2*angle, delta=.02)
        self.assertAlmostEqual(high["vertical_beamwidth_deg"], 2*angle, delta=.02)
        self.assertLess(ac.polar(d, beam_drop_db=3)["samples"][1]["vertical_beamwidth_deg"], 2*angle)

    def test_sphere_refinement_and_distance(self):
        d = design(8500)
        coarse = ac.polar(d, sphere_order=4)
        fine = ac.polar(d, sphere_order=32)
        self.assertGreater(coarse["max_power_delta_db"], .25)
        self.assertLess(fine["max_power_delta_db"], 1e-5)
        a = fine["samples"][0]
        self.assertAlmostEqual(a["sound_power_db"], a["two_plane_db"], delta=.2)
        b = ac.polar({**d, "distance_m":2}, sphere_order=32)["samples"][0]
        self.assertAlmostEqual(b["sound_power_w"], a["sound_power_w"])
        self.assertAlmostEqual(a["sound_power_db"]-b["sound_power_db"], 20*math.log10(2))
        d["points_mm"] = [[0, 0, 100]]
        self.assertEqual(ac.polar(d, sphere_order=32)["samples"][0], a)

    def test_bem_and_room_averaging(self):
        d = design(140, name="cardioid")
        d["angles_deg"] = [[0, 0], [180, 0], [10, 0], [0, -40], [180, 30]]
        r = ac.polar(d)
        row = r["samples"][0]
        self.assertEqual(r, json.loads(cli("polar", "-", stdin=json.dumps(d))))
        self.assertEqual(r["sphere_points"], 288)
        fields = ac.simulate(d)["samples"][0]["fields"]
        h = dict(zip(r["angles_deg"], row["horizontal_db"]))
        v = dict(zip(r["angles_deg"], row["vertical_db"]))
        for field, value in zip(fields, (h[0], h[180], h[10], v[-40], v[150]), strict=True):
            self.assertAlmostEqual(field["spl_db"], value)
        self.assertAlmostEqual(h[0]-h[180], row["front_to_back_db"])
        window = averaged_db([h[x] for x in range(-30, 31, 10)] + [v[-10], v[10]])
        self.assertAlmostEqual(window, row["listening_window_db"])
        groups = [averaged_db(values) for values in (
            [v[-20],v[-30],v[-40]], [v[40],v[50],v[60]],
            [h[x] for x in range(-30, 31, 10)],
            [h[x*s] for s in (-1, 1) for x in range(40, 81, 10)],
            [h[-90], h[180], h[90]])]
        early = averaged_db(groups)
        self.assertAlmostEqual(early, row["early_reflections_db"])
        self.assertAlmostEqual(window-early, row["erdi_db"])
        power = row["sound_power_db"]
        self.assertAlmostEqual(window-power, row["spdi_db"])
        self.assertAlmostEqual(row["predicted_in_room_db"], averaged_db([window]*3+[early]*11+[power]*11))

    def test_imported_radiator(self):
        d, opts = imported()
        report = ac.polar(d, **opts)
        row = report["samples"][0]
        self.assertEqual(report["power_method"], "two_plane")
        self.assertIsNone(row["sound_power_w"])
        self.assertEqual(row["horizontal_beamwidth_deg"], 360)
        for key in ("predicted_in_room_db", "early_reflections_db", "sound_power_db"):
            self.assertAlmostEqual(row[key], row["on_axis_db"])
        omni = ac.polar(d, probe_distance_m=1, **opts)["samples"][0]
        # Replace the omni field by a dipole of equal axial pressure. The
        # analytic spherical mean of cos(theta)^2 is 1/3.
        for i, val in enumerate(d["boundary"]["samples"][0]["h"]):
            val[0] = math.cos(math.radians(i*5))
        dipole = ac.polar(d, probe_distance_m=1, **opts)["samples"][0]
        self.assertAlmostEqual(dipole["axial_di_db"], 10*math.log10(3), delta=.01)
        self.assertAlmostEqual(dipole["sound_power_w"]/omni["sound_power_w"], 1/3, delta=.001)
        self.assertAlmostEqual(dipole["vertical_beamwidth_deg"], 120, delta=.3)

    def test_crossover_cut(self):
        job = json.loads(Path("studies/crossover/two_way.json").read_text())
        d = job.pop("design")
        d.pop("sweep")
        d["hz"] = [900, 2100, 4100]
        d["angles_deg"] = [[0, 0], [0, -30], [0, 30]]
        normal = json.loads(cli("crossover", "-", stdin=json.dumps(dict(job, design=d))))
        report = ac.polar(d, crossover=job)
        for row, sample in zip(report["samples"], normal["samples"], strict=True):
            for angle, field in zip((0, -30, 30), sample["fields"], strict=True):
                idx = report["angles_deg"].index(angle)
                self.assertAlmostEqual(row["vertical_db"][idx], field["spl_db"])

    def test_silence_and_bad_inputs(self):
        d = design(100)
        d.pop("goal")
        d["drivers"]["woofer"]["volts"] = 0
        row = ac.polar(d)["samples"][0]
        self.assertEqual(row["sound_power_w"], 0)
        self.assertEqual(row["on_axis_db"], -300)
        for key in ("spdi_db", "axial_di_db", "vertical_norm_db", "horizontal_beamwidth_deg"):
            self.assertIsNone(row[key])
        for options in (dict(step_deg=7), dict(beam_drop_db=0), dict(sphere_order=9),
                        dict(step_deg=None), dict(typo=4), dict(probe_distance_m=1), dict(crossover=[])):
            with self.subTest(options=options), self.assertRaises(ValueError):
                ac.polar(d, **options)
        d, opts = imported()
        for options in ({}, dict(opts, horizontal_probes=["unknown"]*73),
                        dict(opts, vertical_probes=["theta0"]*73), dict(opts, sphere_order=8)):
            with self.assertRaises(ValueError):
                ac.polar(d, **options)

    def test_examples_against_augmented_solver(self):
        for name in ac.examples():
            with self.subTest(name=name):
                d = ac.example(name)
                r = ac.polar(d)
                # Compare the same direction even if the template requests
                # several probes for an unrelated optimization objective.
                d.pop("goal", None)
                d["angles_deg"] = [[0, 0]]
                ref = ac.simulate(d, reference=True)
                for row, sample in zip(r["samples"], ref["samples"], strict=True):
                    self.assertAlmostEqual(row["on_axis_db"], sample["fields"][0]["spl_db"], places=8)
                    for key in ("horizontal_beamwidth_deg", "vertical_beamwidth_deg"):
                        if row[key] is not None:
                            self.assertTrue(0 <= row[key] <= 360)
