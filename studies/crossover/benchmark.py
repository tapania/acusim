"""End-to-end batch vs separate full crossover reports, including Python JSON I/O."""
import itertools
import json
from pathlib import Path
from statistics import median
from time import perf_counter

import acusim


job = json.loads(Path(__file__).with_name("two_way.json").read_text())
choices = {"parts.L1.l_mH": [1.2, 1.5, 1.8],
           "parts.C1.c_uF": [18, 22, 27],
           "parts.R1.r_ohm": [1.2, 1.5, 1.8]}


def separate():
    best = None
    for point in itertools.product(*choices.values()):
        circuit = {**job, "parts": job["parts"].copy()}
        for name, value in zip(choices, point):
            _, part, field = name.split(".")
            circuit["parts"][part] = {**circuit["parts"][part], field: value}
        summary = acusim.crossover(circuit)["summary"]
        score = (summary["worst_fraction_over_limit"], summary["rmse_db"])
        if best is None or score < best[0]:
            best = (score, circuit)
    return best


def batch():
    return acusim.crossover(dict(job, vary=choices))


def timed(func):
    start = perf_counter()
    result = func()
    return result, (perf_counter()-start)*1000


if __name__ == "__main__":
    batch()
    separate()
    times = []
    for _ in range(3):
        (score, original), slow = timed(separate)
        result, fast = timed(batch)
        assert result["search"]["job"] == original
        assert abs(result["summary"]["rmse_db"]-score[1]) < 1e-10
        times.append((slow, fast))
    slow, fast = map(median, zip(*times))
    print("27 combinations at 121 frequency samples, including Python serialization")
    print(f"Separate reports {slow:.2f} ms, batch {fast:.2f} ms, ratio {slow/fast:.2f}x")
    print(result["search"]["values"], score)
