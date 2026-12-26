"""Compare one measured SPL trace with an Acusim probe, preserving absolute level."""
import argparse
from bisect import bisect_left
import csv
import json
import math
from pathlib import Path

from . import simulate


def compare(design, measurements, *, probe=0, trim_db=0.0):
    """measurements is a sequence of (Hz, SPL dB). trim_db is known source attenuation."""
    result = simulate(design)
    if isinstance(probe, str):
        probe = result.get("probes", []).index(probe)
    rows = result["samples"]
    if not 0 <= probe < len(rows[0]["fields"]) or not math.isfinite(trim_db):
        raise ValueError("invalid probe or trim")
    freq = [row["hz"] for row in rows]
    spl = [row["fields"][probe]["spl_db"] + trim_db for row in rows]
    pairs = []
    skipped = 0
    prev = 0.
    for f, y in measurements:
        if not math.isfinite(f) or not math.isfinite(y) or f <= prev:
            raise ValueError("expected finite values at strictly increasing positive Hz")
        prev = f
        if not freq[0] <= f <= freq[-1]:
            skipped += 1
            continue
        i = bisect_left(freq, f)
        expected = spl[i]
        if f != freq[i]:
            a = math.log(f/freq[i-1])/math.log(freq[i]/freq[i-1])
            expected = spl[i-1] + a*(spl[i]-spl[i-1])
        pairs.append(dict(hz=f, measured_db=y, predicted_db=expected, error_db=y-expected))
    if len(pairs) < 2:
        raise ValueError("need at least two measurements within the modeled sweep")
    errors = [row["error_db"] for row in pairs]
    bias = sum(errors)/len(errors)
    rms = lambda b: math.sqrt(sum((x-b)**2 for x in errors)/len(errors))
    return dict(trim_db=trim_db, samples=pairs, excluded=skipped, mean_offset_db=bias,
                absolute_rmse_db=rms(0.), shape_rmse_db=rms(bias),
                worst=max(pairs, key=lambda row: abs(row["error_db"])),
                warnings=result["warnings"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("design", type=Path)
    parser.add_argument("trace", type=Path, help="CSV columns hz,spl_db, increasing frequency")
    parser.add_argument("--probe", default="0")
    parser.add_argument("--trim-db", type=float, default=0.)
    args = parser.parse_args()
    probe = int(args.probe) if args.probe.isdigit() else args.probe
    try:
        with args.trace.open(encoding="utf-8-sig") as src:
            values = [(float(r["hz"]),float(r["spl_db"])) for r in csv.DictReader(src)]
        print(json.dumps(compare(json.loads(args.design.read_text()), values,
                                 probe=probe, trim_db=args.trim_db), allow_nan=False))
    except (ValueError, KeyError, OSError, TypeError) as err:
        parser.error(str(err))


if __name__ == "__main__":
    main()
