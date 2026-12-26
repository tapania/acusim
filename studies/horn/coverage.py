"""Screen smooth flares for 60 degree coverage. Recheck on unused frequencies."""

import argparse
import json
import math
from pathlib import Path
import acusim as ac


def contour(i, j, steps):
    # Cubic Bezier. Axial and radial controls stay ordered, so no undercuts.
    # First interior point fixes a flat inlet, second sets terminal flare.
    if (i, j) == (0, 0):
        return [[0, 25], [175, 100]]
    wall = []
    for n in range(steps + 1):
        t = n / steps
        b, c, e = 3 * (1 - t) ** 2 * t, 3 * (1 - t) * t * t, t**3
        wall.append([175 * (i / 10 * b + 0.92 * c + e), 25 + 75 * (j / 10 * c + e)])
    return wall


def project(controls, hz, fine):
    d = ac.example("horn")
    del d["sweep"]
    d["hz"] = hz
    d["horn"] = dict(
        wall_mm=contour(*controls, 80 if fine else 24),
        modes=18 if fine else 10,
        elements=120 if fine else 48,
    )
    d["name"] = f"Coverage test {controls}"
    d["angles_deg"] = [[a, 0] for a in range(0, 91, 5)]
    d["goal"].pop("vary")
    d["goal"].pop("budget")
    return d


def score(controls, hz, fine=False):
    d = project(controls, hz, fine)
    result = ac.simulate(d)
    if not result["summary"]["feasible"]:
        raise ValueError(f"{controls} exceeds design limits")
    rows = []
    for s in result["samples"]:
        axis = s["fields"][0]["spl_db"]
        response = [r["spl_db"] - axis for r in s["fields"]]
        rows.append(dict(hz=s["hz"], axis=axis, relative=response))

    def rms(values):
        return math.sqrt(sum(x * x for x in values) / len(rows))

    err = rms(x["relative"][6] + 6 for x in rows)
    # Aim for -1.5 dB at 15 deg, -6 at 30, and <=-12 from 45 deg onward.
    # Discourage candidates that trade too much on-axis level for beamwidth.
    cost = rms(
        math.sqrt(
            (x["relative"][6] + 6) ** 2
            + (x["relative"][3] + 1.5) ** 2
            + max(0, max(x["relative"][9:]) + 12) ** 2
            + max(0, 95 - x["axis"]) ** 2
        )
        for x in rows
    )
    return dict(
        controls=controls,
        cost=cost,
        error_30_db=err,
        min_axis_db=min(x["axis"] for x in rows),
        rows=rows,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    train = list(range(2500, 5501, 500))
    holdout = [x for x in range(2500, 5501, 100) if x not in train]
    candidates = [(0, 0)] + [(i, j) for i in range(1, 9) for j in range(0, 10)]
    winner = min((score(c, train) for c in candidates), key=lambda r: r["cost"])
    selected = winner["controls"]
    report = {
        "train_hz": train,
        "cone": score((0, 0), holdout, True),
        "selected": score(selected, holdout, True),
    }
    for label in ["cone", "selected"]:
        print(label, {k: v for k, v in report[label].items() if k != "rows"})
    if args.out:
        args.out.mkdir(exist_ok=True, parents=True)
        for name, value in [
            ("coverage", report),
            ("selected", project(selected, sorted(train + holdout), True)),
        ]:
            (args.out / (name + ".json")).write_text(json.dumps(value, indent=2) + "\n")


if __name__ == "__main__":
    main()
