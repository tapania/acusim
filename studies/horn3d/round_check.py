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
    d["horn3d"] = dict(cells=n, sections_mm=[[z, 2 * r, 2 * r] for z, r in wall])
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
                dict(
                    profile=kind,
                    ka=k,
                    deg=5 * i,
                    measured=float(ref[k][f"db_{5 * i}"]),
                    simulated=a[i]["spl_db"] - a[0]["spl_db"],
                    axisymmetric=b[i]["spl_db"] - b[0]["spl_db"],
                )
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
