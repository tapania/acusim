"""Run the 3D operator on Post and Hixson's circular horns, without using the 2D solution."""

import csv
import math
from pathlib import Path

import acusim as ac
from acusim.design import horn_profile

ROOT = Path(__file__).resolve().parents[1] / "horn"


def project(kind, n, axial):
    d = ac.example("horn3d")
    d.pop("goal")
    d["name"] = kind + " 3D validation fixture"
    d["notes"] = "Nominal Post and Hixson horn. Hypothetical motor divides out."
    d["hz"] = [k * 343 / (math.tau * 0.271) for k in (2, 4, 10)]
    d["outlets"]["throat"]["area_cm2"] = d["drivers"]["mid"]["sd_cm2"] = math.pi * 2.54**2
    d["angles_deg"] = [[a, 0] for a in range(0, 91, 5)]
    wall = horn_profile(kind, 25.4, 271, 559, segments=axial)["wall_mm"]
    d["horn3d"] = {"cells": n, "sections_mm": [[z, 2 * r, 2 * r] for z, r in wall]}
    return d


def run(kind, n, axial):
    with (ROOT / "post_polar.csv").open() as f:
        ref = {int(x["ka"]): x for x in csv.DictReader(f) if x["profile"] == kind}
    d = project(kind, n, axial)
    result = ac.simulate(d)
    d.pop("horn3d")
    d["horn"] = horn_profile(kind, 25.4, 271, 559, segments=80, modes=18, elements=128)
    separate = ac.simulate(d)
    output = []
    for k, r, s in zip((2, 4, 10), result["samples"], separate["samples"], strict=True):
        a, b = r["fields"], s["fields"]
        for i in range(1, len(a)):
            output.append(
                {
                    "profile": kind,
                    "ka": k,
                    "deg": 5 * i,
                    "measured": float(ref[k][f"db_{5 * i}"]),
                    "simulated": a[i]["spl_db"] - a[0]["spl_db"],
                    "axisymmetric": b[i]["spl_db"] - b[0]["spl_db"],
                }
            )
    return output


def loading(kind, n, axial):
    """Compare complex inlet impedance and the unadjusted Eq. 4.24 axial coefficient."""
    with (ROOT / "post_load.csv").open() as f:
        loads = {float(x["ka"]): x for x in csv.DictReader(f) if x["profile"] == kind}
    with (ROOT / "post_axis.csv").open() as f:
        axis = {float(x["ka"]): float(x["db"]) for x in csv.DictReader(f) if x["profile"] == kind}
    d = project(kind, n, axial)
    d.update(angles_deg=[[0, 0]], distance_m=1, air={"rho": 1.204, "c": 343}, threads=3)
    d["hz"] = [ka * 343 / (math.tau * 0.271) for ka in loads]
    samples = dict(zip(loads, ac.simulate(d)["samples"], strict=True))

    def coefficient(ka):
        r = samples[ka]
        p = complex(*r["fields"][0]["pa"])
        throat = complex(*r["nodes_pa"]["throat"])
        return 20 * math.log10(ka / 0.271 * abs(p / throat))

    output = []
    for ka, row in loads.items():
        re, im = samples[ka]["horn"]["z_normalized"]
        z = complex(float(row["resistance"]), float(row["reactance"]))
        output.append(
            {
                "profile": kind,
                "ka": ka,
                "measured_re": z.real,
                "measured_im": z.imag,
                "simulated_re": re,
                "simulated_im": im,
                "impedance_error": abs(complex(re, im) - z),
                "measured_axis_db": axis[ka],
                "simulated_axis_db": coefficient(ka),
                "shape_error_db": (coefficient(ka) - coefficient(4)) - (axis[ka] - axis[4]),
            }
        )
    return output


if __name__ == "__main__":
    for kind in ("exponential", "tractrix"):
        for n, axial in [(8, 16), (12, 26), (16, 36)]:
            data = run(kind, n, axial)
            for k in (2, 4, 10):
                for key in ["measured", "axisymmetric"]:
                    err = [v["simulated"] - v[key] for v in data if v["ka"] == k]
                    print(
                        kind,
                        n,
                        k,
                        key,
                        round(math.sqrt(sum(x * x for x in err) / len(err)), 4),
                        max(map(abs, err)),
                        flush=True,
                    )
