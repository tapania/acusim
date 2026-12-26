"""Run a reproducible driver-variation study on the full Lumi VII Trial A input."""
import argparse
from copy import deepcopy
import csv
import math
import json
from pathlib import Path
from statistics import median

import acusim as ac
from acusim.measure import simulate_trace, write_trace, read_trace, compare_frd


def check_trims(model, trials, out):
    """Fit two scalar gains to alternating frequencies, score on the other half."""
    grids = []
    for side in (0,1):
        m = deepcopy(model)
        m["hz"] = m["hz"][side::2]
        m["boundary"]["samples"] = m["boundary"]["samples"][side::2]
        grids.append(m)
    train, test = grids
    nominal = {name:d["volts"] for name,d in train["drivers"].items()}
    k = 10**(2/20)
    train["goal"].update(budget=128, vary={"drivers."+key+".volts":[v/k,v*k]
                                           for key,v in nominal.items()})
    rows = []
    for i,trial in enumerate(trials):
        for path,value in trial["values"].items():
            _,name,key = path.split(".")
            for m in grids:
                m["drivers"][name][key]=value
        for name,v in nominal.items():
            test["drivers"][name]["volts"]=v
        before=ac.simulate(test,reference=True,summary=True)["summary"]
        best=ac.optimize(train)
        row={"index":i, "before_db":before["rmse_db"]}
        for name,v in nominal.items():
            volts=best["design"]["drivers"][name]["volts"]
            test["drivers"][name]["volts"]=volts
            row[name+"_trim_db"]=20*math.log10(volts/v)
        after=ac.simulate(test,reference=True,summary=True)["summary"]
        row.update(after_db=after["rmse_db"], feasible=best["best"]["feasible"] and after["feasible"])
        rows.append(row)
    with (out/"gain-trials.csv").open("w",newline="") as fp:
        table=csv.DictWriter(fp,fieldnames=rows[0].keys())
        table.writeheader()
        table.writerows(rows)
    return dict(improved=sum(r["after_db"]<r["before_db"] for r in rows),
                feasible=sum(r["feasible"] for r in rows),
                median_before_db=median(r["before_db"] for r in rows),
                median_after_db=median(r["after_db"] for r in rows))


def study(model, out):
    if model["boundary"]["probes"][0] != "axis_1m" or len(model["hz"]) != 146:
        raise ValueError("use the full trial.acusim.json from verify.py")
    ranges = {}
    for driver in ("HE", "Split"):
        for param, fraction in (("cms_mm_N", .10), ("mmd_g", .05), ("bl_Tm", .05), ("re_ohm", .05)):
            value = model["drivers"][driver][param]
            ranges[f"drivers.{driver}.{param}"] = [value*(1-fraction), value*(1+fraction)]
    result = ac.tolerance(model, ranges, seed=479, samples=256)
    out.mkdir(exist_ok=True, parents=True)
    (out/"variations.json").write_text(json.dumps(result, allow_nan=False)+"\n")
    bad = result["worst_design"]
    check = ac.simulate(bad, reference=True)["summary"]
    assert abs(check["rmse_db"]-result["trials"][result["worst_index"]]["summary"]["rmse_db"]) < 1.e-9
    for name in ("HE","Split"):
        write_trace(out/f"{name}.zma", simulate_trace(model, driver=name))
    path = out/"predicted-axis.frd"
    write_trace(path, simulate_trace(model, probe="axis_1m"))
    err = compare_frd(model, read_trace(path), probe="axis_1m")
    assert err["absolute_rmse_db"] < 1.e-7
    samples = [r["summary"] for r in result["trials"]]
    spans = [s["max_db"]-s["min_db"] for s in samples]
    def width(row):
        return row["p95_db"]-row["p05_db"]
    band = [r for r in result["envelope"] if 30<=r["hz"]<=1000]
    peak = max(band, key=width)
    return dict(held_out_gain_fit=check_trims(model,result["trials"],out),
                samples=len(spans), passed_physical_limits=result["passed"],
                span_db=[min(spans),median(spans),max(spans)],
                max_p90_width_db=width(peak), max_p90_width_hz=peak["hz"],
                nominal_rmse_db=result["nominal"]["rmse_db"], worst_case_rmse_db=check["rmse_db"],
                frd_roundtrip_db=err["absolute_rmse_db"],
                top_effects=[{k:v for k,v in x.items() if k not in ("low","high")}
                             for x in result["sensitivity"][:3]])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("design",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    print(json.dumps(study(json.loads(args.design.read_text()),args.output),indent=2))
