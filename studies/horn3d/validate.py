"""Reproduce the full measured comparison, including the deliberately coarse mesh."""

import argparse
import csv
import json
import math
from pathlib import Path

import measure
import round_check


def metrics(values):
    return {
        "n": len(values),
        "rms": math.sqrt(sum(x * x for x in values) / len(values)),
        "mae": sum(map(abs, values)) / len(values),
        "maximum": max(map(abs, values)),
    }


def write_csv(path, rows):
    with path.open("w") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def check_loading(out, stats):
    rows = []
    for kind in ("exponential", "tractrix"):
        data = round_check.loading(kind, 16, 36)
        stats[kind + " impedance"] = metrics([r["impedance_error"] for r in data])
        rows.extend(data)
    write_csv(out / "loading.csv", rows)
    stats["round impedance"] = metrics([r["impedance_error"] for r in rows])
    stats["round axial"] = metrics([r["simulated_axis_db"] - r["measured_axis_db"] for r in rows])
    stats["round shape"] = metrics([r["shape_error_db"] for r in rows if r["ka"] != 4])


def run(out):
    out.mkdir(exist_ok=True, parents=True)
    records, pressure, metadata = [], [], {}
    for model in measure.MODELS:
        print(model, flush=True)
        for label, n, axial, thickness in [
            ("standard", 10, 20, 7),
            ("fine", 14, 26, 7),
            ("thin", 10, 20, 4),
            ("thick", 10, 20, 10),
        ]:
            info, rows = measure.measure(model, n, axial, thickness, bands=3)
            metadata[model + " " + label] = info
            print(label, info["unknowns"], flush=True)
            if label == "fine":
                d = measure.project(model, n, axial, thickness)
                d["hz"] = [int(r["hz"]) for r in measure.DATA]
                d["angles_deg"] = [[0, 0], [30, 0], [0, 30], [45, 0], [0, 45], [90, 0], [180, 0]]
                (out / (model + ".json")).write_text(json.dumps(d) + "\n")
            for r in rows:
                for a in ("h", "v"):
                    if r[a] is None:
                        raise ValueError(f"no -6 dB crossing for {model} at {r['hz']} Hz")
                    if label == "standard":
                        records.append(
                            {"model": model, "hz": r["hz"], "plane": a, "measured": r[a + "_ref"]}
                        )
                    item = next(
                        x
                        for x in records
                        if (x["model"], x["hz"], x["plane"]) == (model, r["hz"], a)
                    )
                    item[label] = r[a]
                    if label == "fine":
                        for deg, db in enumerate(r[a + "_db"]):
                            pressure.append(
                                {
                                    "model": model,
                                    "hz": r["hz"],
                                    "plane": a,
                                    "angle": deg,
                                    "relative_db": db,
                                }
                            )
    write_csv(out / "beamwidth.csv", records)
    write_csv(out / "cuts.csv", pressure)
    stats = {}
    for m in ["both", *measure.MODELS]:
        for a in ("both", "h", "v"):
            subset = [
                r
                for r in records
                if (a == "both" or r["plane"] == a) and (m == "both" or r["model"] == m)
            ]
            stats[m + " " + a] = metrics([r["fine"] - r["measured"] for r in subset])
    stats["resolution"] = metrics([r["fine"] - r["standard"] for r in records])
    stats["thickness"] = metrics([r["thick"] - r["thin"] for r in records])
    circular = []
    for kind in ("exponential", "tractrix"):
        print(kind, flush=True)
        circular += round_check.run(kind, 16, 36)
    write_csv(out / "round.csv", circular)
    for k in ("measured", "axisymmetric"):
        stats["round " + k] = metrics([r["simulated"] - r[k] for r in circular])
    check_loading(out, stats)
    (out / "results.json").write_text(
        json.dumps({"metrics": stats, "meshes": metadata}, indent=2) + "\n"
    )
    for name, obj in stats.items():
        print(name, *(f"{k}={v:.3f}" for k, v in obj.items()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build/horn3d"))
    run(parser.parse_args().out)
