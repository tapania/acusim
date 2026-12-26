"""Compare one polar job with four independent Acusim sweeps on matching directions."""
import argparse
import json
import math
from statistics import median
import time

import numpy as np

import acusim


def sphere(n):
    # Independent quadrature nodes and weights from NumPy.
    nodes, weights = np.polynomial.legendre.leggauss(n)
    directions = []
    for z in nodes:
        r = math.sqrt(1-z*z)
        for j in range(2*n):
            phi = (j+.5)*math.pi/n
            directions.append([math.degrees(math.atan2(r*math.cos(phi), z)),
                               math.degrees(math.asin(r*math.sin(phi)))])
    return directions, np.repeat(weights/(4*n), 2*n)


def compare(name, repeats):
    design = acusim.example(name)
    h = [[a, 0] for a in range(-180, 180, 5)]
    # The vertical plane shares its two axial points with the horizontal plane.
    v = [[0, a] if abs(a) <= 90 else [180, math.copysign(180-abs(a), a)]
         for a in range(-175, 180, 5) if a]
    fine, wf = sphere(12)
    coarse, wc = sphere(6)
    sweeps = [dict(design, angles_deg=angles) for angles in [h, v, fine, coarse]]

    def run_separate():
        return [acusim.simulate(d)["samples"] for d in sweeps]

    def run_joint():
        return acusim.polar(design)["samples"]

    # Warm both paths and check the returned fields before timing.
    rows = run_joint()
    output = run_separate()
    hs, vs, fs, cs = [np.array([[field["spl_db"] for field in row["fields"]]
                                 for row in samples]) for samples in output]
    def power(grid, weights):
        return 10*np.log10(10**(grid/10) @ weights)
    f, c = power(fs, wf), power(cs, wc)
    actual_h = np.array([s["horizontal_db"] for s in rows])[:, :-1]
    actual_v = np.array([s["vertical_db"] for s in rows])[:, [i for i in range(1,72) if i!=36]]
    power_db = np.array([s["sound_power_db"] for s in rows])
    delta = np.array([s["power_delta_db"] for s in rows])
    error = max(float(np.max(abs(a-b))) for a,b in (
        (actual_h,hs), (actual_v,vs), (power_db,f), (delta,abs(f-c))))
    if not math.isfinite(error) or error > 1e-8:
        raise ValueError(f"{name} disagrees with separate sweeps by {error} dB")

    def elapsed(fn):
        t = time.perf_counter()
        out = fn()
        ms = 1000*(time.perf_counter()-t)
        if not out:
            raise ValueError("empty output")
        return ms

    joint, separate = [], []
    for i in range(repeats):
        # Alternate order to distribute cache and scheduling effects.
        if i%2:
            joint.append(elapsed(run_joint))
        separate.append(elapsed(run_separate))
        if not i%2:
            joint.append(elapsed(run_joint))
    return dict(name=name, repeats=repeats, frequencies=len(rows),
                directions=sum(len(d["angles_deg"]) for d in sweeps),
                joint_ms=median(joint), separate_ms=median(separate),
                ratio=median(separate)/median(joint), max_error_db=error)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repeats", type=int, default=5)
    opts = parser.parse_args()
    if opts.repeats < 1:
        parser.error("repeats must be positive")
    for name in ("two_way", "cardioid"):
        print(json.dumps(compare(name, opts.repeats)), flush=True)
