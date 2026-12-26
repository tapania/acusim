"""Small offline reference checks. Full digitization lives in studies/replication."""

import json
import math
import unittest

import acusim as ac
from test_api import cli

# unittest discovery runs in the repository root.
from studies.replication.models import dayton, peerless, satori, suspended


class Replication(unittest.TestCase):
    def test_driver_contract(self):
        for props in (
            dict(creep_beta=0.1),
            dict(creep_hz=66),
            dict(creep_hz=66, creep_beta=-0.2),
            dict(ke_ohm_sqrt_s=0.01),
            dict(ke_ohm_sqrt_s=0, l2_mH=1, r2_ohm=5),
        ):
            model = ac.example()
            model["drivers"]["woofer"].update(props)
            with self.assertRaises(ValueError):
                ac.validate(model)
        pr = peerless([60, 80])
        pr["drivers"]["pr"].update(creep_beta=0.1, creep_hz=45)
        ac.validate(pr)
        pr["drivers"]["pr"].update(ke_ohm_sqrt_s=0.04)
        with self.assertRaises(ValueError):
            ac.validate(pr)

    def test_seas_replay(self):
        # Published ADV_L16RNX parameters. Compare to the measured 45.012 Hz
        # sample, not the model's peak or its impedance at a fitted resonance.
        w = dict(
            front="front",
            back="rear",
            sd_cm2=104,
            re_ohm=5.7212,
            bl_Tm=7.0089,
            mmd_g=14.8959,
            cms_mm_N=0.7849,
            rms_Ns_m=1.714,
            creep_beta=0.1034,
            creep_hz=1.5 * 44.985,
            le_mH=0.1258,
            l2_mH=1.1774,
            r2_ohm=562.405,
            ke_ohm_sqrt_s=0.0386,
        )
        for mass, hz, ohm in [
            (0, 45.012, 29.0178),
            (8.017, 36.204, 27.7584),
            (16.048, 30.9, 26.8604),
        ]:
            fixture = suspended(w, [hz], mass)
            answer = ac.simulate(fixture)
            self.assertEqual(answer, json.loads(cli("simulate", "-", stdin=json.dumps(fixture))))
            z = answer["samples"][0]["drivers"]["woofer"]["z_ohm"]
            self.assertAlmostEqual(abs(complex(*z)), ohm, delta=0.4)

    def test_peerless_against_winisd(self):
        # A few graph readings, with tolerance for digitization and losses.
        rows = ac.simulate(peerless([60, 70, 80, 100, 150]))["samples"]
        for row, spl, mm in zip(
            rows, [65.4, 73.9, 76.7, 76.7, 78.9], [0.85, 1.12, 0.86, 0.33, 0.08], strict=True
        ):
            self.assertAlmostEqual(row["fields"][0]["spl_db"], spl, delta=0.8)
            self.assertAlmostEqual(row["drivers"]["pr"]["peak_mm"], mm, delta=0.06)
        self.assertAlmostEqual(rows[2]["drivers"]["w"]["peak_mm"], 0.46, delta=0.05)

    def test_empty_line(self):
        # Calibrated at <=180 Hz, read back two higher CLIO peaks.
        grid = list(range(225, 451))
        rows = ac.simulate(dayton(grid, length_mm=1030.75, loss=0.12424))["samples"]
        z = [abs(complex(*r["drivers"]["w"]["z_ohm"])) for r in rows]
        for lo, hi, hz, ohm in [(225, 290, 252, 5.4), (375, 450, 411, 3.75)]:
            i = max((i for i, f in enumerate(grid) if lo <= f <= hi), key=z.__getitem__)
            self.assertAlmostEqual(grid[i], hz, delta=6)
            self.assertAlmostEqual(z[i], ohm, delta=0.3)

    def test_parallel_tuning(self):
        rows = ac.simulate(satori([35, 37, 37.65, 38, 39]))["samples"]

        def impedance(row):
            a, b = [complex(*d["z_ohm"]) for d in row["drivers"].values()]
            self.assertTrue(math.isclose(abs(a), abs(b), rel_tol=1e-10))
            return abs(1 / (1 / a + 1 / b))

        self.assertEqual(min(rows, key=impedance)["hz"], 37.65)
