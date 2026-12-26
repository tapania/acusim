"""Reproduce the measurements and independent FEM example. See README.md."""

import argparse
import csv
import json
import math
from pathlib import Path
from time import perf_counter

import acusim as ac
from acusim.design import horn_profile

ROOT = Path(__file__).resolve().parent
ANGLES = list(range(0, 91, 5))
C = 343.0
AIR = 1.204 * C


def data(name):
    with (ROOT / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


def rms(xs):
    return math.sqrt(sum(abs(x) ** 2 for x in xs) / len(xs))


def project(h, frequencies, finite=False):
    d = ac.example("horn")
    del d["goal"], d["sweep"]
    d.update(
        horn=h,
        hz=frequencies,
        air={"rho": 1.204, "c": C},
        name="Acoustic test fixture",
        notes="Placeholder motor for normalized transfer only.",
    )
    area = math.pi * (h["wall_mm"][0][1] / 10) ** 2
    d["outlets"]["throat"]["area_cm2"] = d["drivers"]["mid"]["sd_cm2"] = area
    if finite:
        del d["angles_deg"]
        d["points_mm"] = [
            [1000 * math.sin(math.radians(a)), 0, 1000 * math.cos(math.radians(a))] for a in ANGLES
        ]
    else:
        d["angles_deg"] = [[a, 0] for a in ANGLES]
    return d


def run(name, design, save):
    if save:
        (save / (name + ".json")).write_text(json.dumps(design, indent=2) + "\n")
    return ac.simulate(design)["samples"]


def post(kind, modes, elements, segments, save):
    loads = [x for x in data("post_load") if x["profile"] == kind]
    polars = [x for x in data("post_polar") if x["profile"] == kind]
    kas = sorted({float(x["ka"]) for x in loads + polars})
    wall = horn_profile(kind, 25.4, 271, 559, segments=segments, modes=modes, elements=elements)
    d = project(wall, [x * C / (math.tau * 0.271) for x in kas])
    rows = dict(zip(kas, run(kind, d, save), strict=True))
    output = []
    for x in loads:
        ka = float(x["ka"])
        z = rows[ka]["horn"]["z_normalized"]
        for i, k in enumerate(("resistance", "reactance")):
            output.append((kind, k, ka, float(x[k]), z[i]))

    # Eq. 4.24 gives a dimensionless coefficient proportional to kr*p.
    # Retain the unadjusted comparison. Also compare shape relative to ka=4.
    def axial(ka):
        r = rows[ka]
        pressure = complex(*r["fields"][0]["pa"])
        throat = complex(*r["nodes_pa"]["throat"])
        return 20 * math.log10(ka / 0.271 * abs(pressure / throat))

    axis = {float(x["ka"]): float(x["db"]) for x in data("post_axis") if x["profile"] == kind}
    for ka, ref in axis.items():
        output.append((kind, "coefficient", ka, ref, axial(ka)))
        if ka != 4:
            output.append((kind, "relative", ka, ref - axis[4], axial(ka) - axial(4)))
    for x in polars:
        ka = int(x["ka"])
        f = rows[ka]["fields"]
        for a, p in zip(ANGLES, f, strict=True):
            output.append(
                (kind, "ka" + str(ka), a, float(x[f"db_{a}"]), p["spl_db"] - f[0]["spl_db"])
            )
    return output


def cone(modes, elements, save, finite=True):
    # COMSOL includes a 25 mm long straight feed before the cone.
    h = dict(wall_mm=[[0, 25], [25, 25], [200, 100]], modes=modes, elements=elements)
    axis = data("cone_axis")
    hz = [int(x["hz"]) for x in axis]
    d = project(h, hz, finite)
    rows = run("cone", d, save)

    def spl(r, i):
        # RMS input flow for a 1 Pa *peak* incident plane wave at the feed.
        z = complex(*r["horn"]["z_normalized"])
        flow = math.sqrt(2) * math.pi * 0.025**2 / (AIR * (1 + z))
        transfer = complex(*r["fields"][i]["pa"]) / complex(*r["outlets_m3_s"]["throat"])
        return 20 * math.log10(abs(transfer * flow) / 2e-5)

    results = [
        ("cone", "axis", f, float(x["db"]), spl(r, 0))
        for f, x, r in zip(hz, axis, rows, strict=True)
    ]
    for i, x in enumerate(data("cone_polar")):
        assert ANGLES[i] == int(x["angle_deg"])
        results.append(("cone", "polar", ANGLES[i], float(x["db"]), spl(rows[hz.index(5000)], i)))
    return results


def summary(rows):
    by = {}
    for kind, metric, x, ref, calc in rows:
        err = calc - ref
        if metric.startswith("ka"):
            if x == 0:
                continue  # on-axis normalization
            by.setdefault(kind + " polar", []).append(err)
            by.setdefault("all polar", []).append(err)
        by.setdefault(kind + " " + metric, []).append(err)
    for k in ("exponential", "tractrix"):
        if k + " resistance" not in by:
            continue
        by[k + " impedance"] = [
            complex(a, b) for a, b in zip(by[k + " resistance"], by[k + " reactance"], strict=True)
        ]
    return {
        k: dict(
            n=len(v),
            rms=rms(v),
            worst=max(map(abs, v)),
            mean=sum(v) / len(v) if not isinstance(v[0], complex) else None,
        )
        for k, v in by.items()
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, help="write projects, metrics and point comparisons")
    args = parser.parse_args()
    if args.out:
        args.out.mkdir(exist_ok=True, parents=True)
    stats = {}
    output = {}
    for label, m, n, s in [
        ("webster", 1, 128, 80),
        ("standard", 18, 128, 80),
        ("fine", 26, 240, 160),
    ]:
        start = perf_counter()
        save = args.out if label == "standard" else None
        rows = cone(m, n, save)
        for k in ("exponential", "tractrix"):
            rows += post(k, m, n, s, save)
        output[label] = rows
        stats[label] = summary(rows)
        print(f"{label}  {perf_counter() - start:.3f} s", flush=True)
    diff = []
    for a, b in zip(output["standard"], output["fine"], strict=True):
        assert a[:4] == b[:4]
        diff.append((*a[:3], a[4], b[4]))
    stats["refinement"] = summary(diff)
    stats["far_extrapolation"] = summary(cone(18, 128, None, False))
    print("RMS error".ljust(27), *(k.rjust(10) for k in stats))
    for k in stats["standard"]:
        print(k.ljust(27), *(f"{v[k]['rms']:10.4f}" if k in v else "" for v in stats.values()))
    if args.out:
        (args.out / "metrics.json").write_text(json.dumps(stats, indent=2) + "\n")
        with (args.out / "comparison.csv").open("w") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(["profile", "curve", "x", "reference", *output])
            for group in zip(*output.values(), strict=True):
                assert all(g[:4] == group[0][:4] for g in group)
                w.writerow([*group[0][:4], *(round(g[4], 6) for g in group)])


if __name__ == "__main__":
    main()
