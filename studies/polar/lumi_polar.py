"""Generate signed horizontal and vertical cuts from the Lumi VII operator archive."""
import argparse
import json
from pathlib import Path
import sys

import acusim

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lumi"))
from lumi import archive, build
from filters import candidate


def job(path, distance=2, trial=False, mesh="full"):
    """Build an imported polar job at either of the two supplied radii."""
    if distance not in (1, 2):
        raise ValueError("the archive provides complete cuts at 1 and 2 metres")
    arrays, dsp = archive(path, mesh)
    if trial:
        dsp = candidate(dsp)
    start = (distance-1)*146
    # In the Lumi operator each sphere has a 73-point horizontal cut followed
    # by 73 vertical samples, each ordered from -180 through +180 inclusive.
    probes = {"far_front":-37, "far_back":-1}

    def cut(plane, offset):
        ids = []
        for i, angle in enumerate(range(-180, 181, 5)):
            name = "axis" if angle == 0 else "back" if abs(angle) == 180 else f"{plane}{angle}"
            probes.setdefault(name, start + offset + i)
            ids.append(name)
        return ids

    h = cut("h", 0)
    v = cut("v", 73)
    model = build(arrays, dsp, probes=probes)
    model["notes"] += f" Finite {distance} m polar cuts. The first two probes give the far-field comparison."
    del model["goal"]
    return dict(design=model, step_deg=5, horizontal_probes=h, vertical_probes=v)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive")
    parser.add_argument("output", type=Path)
    parser.add_argument("--distance", type=int, choices=(1, 2), default=2)
    parser.add_argument("--mesh", choices=("full", "check"), default="full")
    parser.add_argument("--trial", action="store_true", help="use Trial A instead of the original filters")
    parser.add_argument("--job", action="store_true", help="write the job for CLI replay instead of the results")
    args = parser.parse_args()
    opts = job(args.archive, args.distance, args.trial, args.mesh)
    if args.job:
        out = opts
    else:
        design = opts.pop("design")
        out = acusim.polar(design, **opts)
        # Compare with the independently supplied horizontal far field.
        # The archive has no corresponding far-field vertical cut.
        boundary = design["boundary"]
        boundary["probes"] = boundary["probes"][:2]
        for sample in boundary["samples"]:
            sample["h"] = sample["h"][:2*len(boundary["sources"])]
        far = acusim.simulate(design)["samples"]
        for row, comparison in zip(out["samples"], far, strict=True):
            front, back = comparison["fields"]
            row["far_front_to_back_db"] = front["spl_db"] - back["spl_db"]
        out["warnings"].append("Finite sphere centred on the head. Downward probes approach the vent, "
                               "especially at 1 m. Use far_front_to_back_db for rear rejection.")
        out["finite_radius_m"] = args.distance
        out["preset"] = "trial" if args.trial else "original"
    args.output.write_text(json.dumps(out, allow_nan=False, separators=(",", ":"))+"\n")


if __name__ == "__main__":
    main()
