"""Interchange, measured response checks, independent electromechanical fit fixtures."""

import cmath
from copy import deepcopy
from importlib.util import find_spec
import json
import math
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import unittest

import acusim
from acusim.measure import compare_frd, fit_ts, read_trace, simulate_trace, write_trace
from studies.measure.synthetic import sweep


def cli(*args, ok=True):
    p = subprocess.run([sys.executable, "-m", "acusim.measure", *args],
                       text=True, capture_output=True, timeout=60)
    if ok:
        assert p.returncode == 0, p.stderr
        return json.loads(p.stdout)
    assert p.returncode == 2 and not p.stdout, (p.returncode, p.stdout, p.stderr)
    return json.loads(p.stderr)["error"]


class Measurements(unittest.TestCase):
    def test_text_formats(self):
        with tempfile.TemporaryDirectory() as tmp:
            src = Path(tmp, "trace.FRD")
            src.write_text("\ufeff* REW\n! test\nFreq (Hz), SPL, Phase\n10, 70.0, -180\n"
                           "2e1;80;361 // unwrapped\n30  81.1\t+0.125 # test\n", encoding="utf-8")
            trace = read_trace(src)
            self.assertEqual(trace, dict(kind="frd", hz=[10, 20, 30], spl_db=[70, 80, 81.1],
                                         phase_deg=[-180, 361, .125]))
            out = Path(tmp, "out.frd")
            write_trace(out, trace)
            self.assertEqual(read_trace(out), trace)
            with self.assertRaises(ValueError):
                write_trace(Path(tmp, "out.zma"), trace)
            src.write_text("10 70\n20 75\n")
            self.assertNotIn("phase_deg", read_trace(src))
            with self.assertRaises(ValueError):
                read_trace(src, kind="zma")

    def test_bad_rows(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp, "z.zma")
            for bad in ["# no data", "10 -1 0", "nan 1", "10 1\n10 2", "10 1\n9 2",
                        "0 1", "2 4 0\n3 4", "1 2 3 4", "10 4 0\n20 inf 0",
                        "100 5 0\n200 nope 4", "1,,2", "1 2 3,"]:
                path.write_text(bad)
                with self.subTest(bad=bad), self.assertRaises(ValueError):
                    read_trace(path)

    def test_pressure_phase_and_bias(self):
        d = acusim.example("two_way")
        d["angles_deg"] = [[0, 0], [30, 0]]
        trace = simulate_trace(d, probe=1)
        for f, db, phase, row in zip(trace["hz"], trace["spl_db"], trace["phase_deg"],
                                     acusim.simulate(d)["samples"]):
            self.assertEqual(f, row["hz"])
            p = cmath.rect(2e-5*10**(db/20), math.radians(phase))
            self.assertAlmostEqual(p, complex(*row["fields"][1]["pa"]))
        trace["spl_db"] = [s - 29.5 for s in trace["spl_db"]]
        r = compare_frd(d, trace, probe=1, trim_db=-30)
        self.assertAlmostEqual(r["shape_rmse_db"], 0)
        self.assertAlmostEqual(r["mean_offset_db"], .5)
        with self.assertRaises(ValueError):
            compare_frd(d, sweep())
        with self.assertRaises(ValueError):
            simulate_trace(d, probe=-1)

    def test_undriven_ports_shorted_and_no_dsp(self):
        d = json.loads(Path("studies/lumi/check.acusim.json").read_text())
        model = deepcopy(d)
        z = simulate_trace(d, driver="HE")
        self.assertEqual(model, d)
        self.assertEqual(simulate_trace(d, probe="axis_1m"), simulate_trace(d))
        model["drivers"]["Split"]["volts"] = 0
        # The remaining single-channel ratio V/I is independent of HE filters.
        rows = acusim.simulate(model)["samples"]
        for mag, deg, row in zip(z["ohm"], z["phase_deg"], rows):
            self.assertAlmostEqual(cmath.rect(mag, math.radians(deg)),
                                   complex(*row["drivers"]["HE"]["z_ohm"]))
        with self.assertRaises(ValueError):
            simulate_trace(d, driver="absent")
        with self.assertRaises(ValueError):
            simulate_trace(d, probe=0, driver="HE")

    def test_cli_trace_pipeline(self):
        with tempfile.TemporaryDirectory() as tmp:
            frd = Path(tmp, "a.frd")
            self.assertEqual(cli("export", "@sealed", frd)["points"], 121)
            self.assertAlmostEqual(cli("compare", "@sealed", frd)["absolute_rmse_db"], 0.)
            zma = Path(tmp, "a.zma")
            self.assertEqual(cli("export", "@sealed", zma, "--driver", "woofer")["kind"], "zma")
            trace = Path(tmp, "a.json")
            trace.write_text(json.dumps(cli("read", zma)))
            dest = Path(tmp, "b.zma")
            cli("write", trace, dest)
            self.assertEqual(read_trace(dest), read_trace(zma))
            self.assertIn("extension", cli("export", "@sealed", zma, ok=False))


@unittest.skipUnless(find_spec("numpy") and find_spec("scipy"), "T/S fit needs NumPy and SciPy")
class JointFit(unittest.TestCase):
    def test_known_loads_different_grids(self):
        for load, options in ((sweep(mass_g=9), {"added_mass_g": 9}),
                              (sweep(box_l=12), {"sealed_l": 12})):
            # Use only every second sample for the loaded trace. No resampling.
            load = {k: v[::2] if isinstance(v, list) else v for k, v in load.items()}
            fit = fit_ts(sweep(), load, sd_cm2=120, air_mass_g=1., box_l=8,
                         band_hz=[12, 400], **options)
            self.assertFalse(fit["warnings"])
            self.assertLess(fit["diagnostics"]["free"]["rms_ohm"], 1e-6)
            self.assertLess(fit["diagnostics"]["loaded"]["rms_ohm"], 1e-6)
            d = fit["design"]
            self.assertEqual(d["nodes"]["box"], 8)
            self.assertTrue(acusim.validate(d)["valid"])
            v = d["drivers"]["woofer"]
            self.assertAlmostEqual(v["mmd_g"], 17, places=5)
            self.assertAlmostEqual(v["cms_mm_N"], .75, places=5)
            self.assertAlmostEqual(v["rms_Ns_m"], 1.3, places=5)
            self.assertAlmostEqual(v["bl_Tm"], 6.6, places=5)
            t = fit["ts"]
            self.assertAlmostEqual(t["mms_g"], 18, places=5)
            self.assertAlmostEqual(t["vas_l"], 15.298134768, places=5)
            self.assertAlmostEqual(t["qts"], .556048552, places=5)
            self.assertAlmostEqual(t["le_mH"], .32, places=5)
            self.assertAlmostEqual(t["re_ohm"], 5.8, places=5)

    def test_lr2_fit_and_native_holdout(self):
        free, loaded = sweep(lr2=True), sweep(lr2=True, mass_g=9)
        kw = dict(added_mass_g=9, sd_cm2=120, air_mass_g=0, box_l=12)
        plain = fit_ts(free, loaded, **kw)
        self.assertGreater(plain["diagnostics"]["free"]["relative_rms_pct"], 10)
        self.assertTrue(plain["warnings"])
        fit = fit_ts(free, loaded, lr2=True, **kw)
        self.assertAlmostEqual(fit["ts"]["l2_mH"], 1.4, places=5)
        self.assertAlmostEqual(fit["ts"]["r2_ohm"], 3.2, places=5)
        self.assertLess(fit["diagnostics"]["free"]["rms_ohm"], 1e-6)
        # A third mechanical load, absent in fitting. Suppress the front air
        # load to reproduce the independent fixture's ideal sealed spring.
        held = sweep(box_l=12, lr2=True)
        design = fit["design"]
        del design["sweep"]
        design["hz"] = held["hz"]
        design["boundary"] = dict(sources=["front"], probes=["test"], samples=[
            dict(hz=f, z=[[0, 0]], h=[[1, 0]]) for f in held["hz"]])
        replay = simulate_trace(design, driver="woofer")
        for key in ["ohm", "phase_deg"]:
            self.assertLess(max(abs(a-b) for a, b in zip(replay[key], held[key])), 1e-5)

    def test_seeded_motor_population(self):
        # Exercise narrow mechanical peaks, different added loads and coil poles.
        import numpy as np
        rng = np.random.default_rng(42)
        for lr2 in (False, True):
            for mass in (False, True):
                for i in range(20):
                    with self.subTest(lr2=lr2, mass=mass, case=i):
                        m = 10**rng.uniform(-2.6, -.6)
                        re = rng.uniform(2, 8)
                        le = rng.uniform(0, .0015)
                        l2, r2 = rng.uniform(.00025, .002), rng.uniform(2, 6)
                        fs = rng.uniform(22, 120)
                        w = fs*math.tau
                        rms = m*w/rng.uniform(1, 12)
                        bl_squared = rng.uniform(10, 55)*rms
                        k = w*w*m
                        shift = rng.uniform(.25, 2.)
                        hz = fs*np.geomspace(.20, 30, 181)
                        s = 2j*np.pi*hz
                        coil = re+s*le
                        if lr2:
                            coil += r2*s*l2/(r2+s*l2)

                        def fixture(load):
                            mech = rms + s*m*(1+load*mass) + k/s*(1+load*(not mass))
                            z = coil + bl_squared/mech
                            return dict(kind="zma", hz=hz.tolist(), ohm=abs(z).tolist(),
                                        phase_deg=np.angle(z, deg=True).tolist())

                        if mass:
                            kw = dict(added_mass_g=1000*m*shift)
                        else:
                            kw = dict(sealed_l=1000*1.204*343**2*.012**2/(k*shift))
                        r = fit_ts(fixture(0), fixture(shift), sd_cm2=120,
                                   air_mass_g=0, lr2=lr2, **kw)
                        self.assertLess(abs(r["ts"]["mms_g"]/(m*1000)-1), 1e-4)
                        self.assertLess(abs(r["ts"]["fs_hz"]/fs-1), 1e-4)

    def test_noisy_and_outlier(self):
        free, loaded = sweep(lr2=True), sweep(mass_g=9, lr2=True)
        rng = random.Random(67)
        for t in (free, loaded):
            t["phase_deg"] = [v+rng.gauss(0, .1) for v in t["phase_deg"]]
            t["ohm"] = [v*(1+rng.gauss(0, .002)) for v in t["ohm"]]
            t["ohm"][60] *= 6
        fit = fit_ts(free, loaded, sd_cm2=120, air_mass_g=1., added_mass_g=9, lr2=True)
        self.assertTrue(fit["warnings"])
        self.assertEqual(fit["diagnostics"]["free"]["worst_hz"], free["hz"][60])
        for key, target in [("mms_g", 18), ("fs_hz", 43.31649), ("vas_l", 15.29813),
                            ("l2_mH", 1.4), ("r2_ohm", 3.2)]:
            self.assertLess(abs(fit["ts"][key]/target-1), .01)

    def test_reject_ambiguous_measurements(self):
        free, loaded = sweep(), sweep(mass_g=9)
        kw = dict(sd_cm2=120, air_mass_g=1., added_mass_g=9)
        for change in (dict(added_mass_g=None), dict(sealed_l=10), dict(added_mass_g=0),
                       dict(air_mass_g=50), dict(sd_cm2=-1), dict(band_hz=(10, 11)),
                       dict(band_hz=(100, 10)), dict(band_hz=(300, 1800))):
            with self.subTest(change=change), self.assertRaises(ValueError):
                fit_ts(free, loaded, **{**kw, **change})
        for bad in (free, sweep(box_l=12), {k:v for k,v in loaded.items() if k != "phase_deg"}):
            with self.assertRaises(ValueError):
                fit_ts(free, bad, **kw)

    def test_cli_fit_design(self):
        with tempfile.TemporaryDirectory() as tmp:
            free, loaded = (Path(tmp, name+".zma") for name in ("free", "box"))
            write_trace(free, sweep())
            write_trace(loaded, sweep(box_l=12))
            design = cli("fit", free, loaded, "--sd-cm2", "120", "--air-mass-g", "1",
                         "--sealed-l", "12", "--design-only")
            self.assertEqual(acusim.simulate(design, summary=True)["summary"]["frequencies"], 241)
