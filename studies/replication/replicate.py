"""Rebuild public plots and predict unseen added-mass measurements with Acusim."""

import argparse
import csv
import json
from pathlib import Path

import acusim as ac
import numpy as np
from acusim.measure import fit_ts
from models import dayton, peerless, satori, suspended
from scipy.optimize import least_squares
from sources import digitize, inputs


def dump(path, values):
    path.write_text(json.dumps(values, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def table(path, **columns):
    with path.open("w", newline="", encoding="utf-8") as file:
        w = csv.writer(file)
        w.writerow(columns)
        w.writerows(zip(*columns.values(), strict=True))


def rms(x):
    return float(np.mean(np.abs(x) ** 2) ** 0.5)


def calc(model, out=None, name=None):
    """Save replayable designs. Cross-check every reported sample against augmented MNA."""
    a = ac.simulate(model)["samples"]
    if out is not None:
        b = ac.simulate(model, reference=True)["samples"]

        def channels(row):
            for motor in row["drivers"].values():
                yield from motor["velocity_m_s"]
                yield from motor.get("current_a", [])
            for port in row["outlets_m3_s"].values():
                yield from port

        for x, y in zip(a, b, strict=True):
            diff = max(abs(u - v) for u, v in zip(channels(x), channels(y), strict=True))
            if not diff <= 1e-9:
                raise ArithmeticError(f"solver discrepancy at {x['hz']} Hz in {name}")
        dump(out / (name + ".acusim.json"), model)
    return a


def zcoil(rows, key="w"):
    return np.array([complex(*r["drivers"][key]["z_ohm"]) for r in rows])


def curve(folder, key, hz, *, blue=False):
    f, y = digitize(folder, key, blue=blue)
    a = np.searchsorted(f, hz)
    if a.min() == 0 or a.max() >= len(f) or np.max(f[a] / f[a - 1]) > 1.05:
        raise ValueError(f"{key} does not cover the requested grid")
    return np.interp(np.log(hz), np.log(f), y)


def extremum(hz, y, low, high, *, minimum=False):
    ix = np.flatnonzero((hz >= low) & (hz <= high))
    pos = ix[np.argmin(y[ix]) if minimum else np.argmax(y[ix])]
    return [float(hz[pos]), float(y[pos])]


def transmission_line(folder, out):
    f = np.geomspace(30.0, 500.0, 601)
    refs = [curve(folder, f"fig{i}.jpg", f) for i in range(7)]
    z, lt_z, cone, lt_cone, end, lt_end, lt_x = refs
    # Calibrate only on the two bass peaks in measured electrical impedance.
    # No pressure or excursion curve enters the fit. Keep tap spacing fixed.
    train = f <= 180
    grid = np.flatnonzero(train)[::4]

    def residual(params):
        model = dayton(f[grid], length_mm=params[0], loss=params[1])
        return np.abs(zcoil(calc(model))) - z[grid]

    fit = least_squares(
        residual, [1000.0, 0.02], bounds=([900.0, 0.0], [1100.0, 0.3]), x_scale="jac"
    )
    if not fit.success:
        raise ValueError(fit.message)
    result = dict(
        calibration=dict(
            length_mm=fit.x[0], loss_Np_m=fit.x[1], samples=len(grid), max_hz=f[grid[-1]]
        )
    )
    cols = dict(
        hz=f,
        measured_ohm=z,
        ltspice_ohm=lt_z,
        measured_cone_db=cone,
        ltspice_cone_db=lt_cone,
        measured_end_db=end,
        ltspice_end_db=lt_end,
        ltspice_rms_mm=lt_x,
    )
    for name, m in [
        ("nominal", dayton(f)),
        ("calibrated", dayton(f, length_mm=fit.x[0], loss=fit.x[1])),
    ]:
        rows = calc(m, out, "dayton-" + name)
        zp = abs(zcoil(rows))
        xp = np.array([r["drivers"]["w"]["peak_mm"] for r in rows]) / np.sqrt(2)
        cols[name + "_ohm"], cols[name + "_rms_mm"] = zp, xp
        result[name] = dict(
            measured_rms_ohm=rms(zp - z),
            ltspice_rms_ohm=rms(zp - lt_z),
            measured_low_rms_ohm=rms((zp - z)[train]),
            measured_high_rms_ohm=rms((zp - z)[~train]),
            ltspice_excursion_rms_mm=rms(xp - lt_x),
        )
        for port, meas, lt in (("cone", cone, lt_cone), ("end", end, lt_end)):
            u = np.array([complex(*r["outlets_m3_s"][port]) for r in rows])
            db = 20 * np.log10(abs(u) * m.get("air", {}).get("rho", 1.204) * f / 2.0e-5)
            cols[name + "_" + port + "_db"] = db
            # CLIO traces are explicitly UNCAL. Compare shape after a single dB shift.
            delta = db - meas
            result[name][port] = dict(
                ltspice_rms_db=rms(db - lt),
                mean_offset_db=delta.mean(),
                measured_shape_rms_db=rms(delta - delta.mean()),
            )
    result["peaks_hz_ohm"] = {
        tag: [
            extremum(f, cols[tag + "_ohm"], a, b)
            for a, b in ((40, 75), (100, 150), (225, 290), (375, 450))
        ]
        for tag in ("measured", "ltspice", "nominal", "calibrated")
    }
    table(out / "dayton.csv", **cols)
    return result


def enclosures(folder, out):
    f = np.geomspace(20.0, 200.0, 481)
    result = {}
    cols = dict(hz=f)
    for tag in ("passive", "sealed"):
        pr = tag == "passive"
        rows = calc(peerless(f, passive=pr), out, "peerless-" + tag)
        items = [
            ("spl_db", "SPL.png", [r["fields"][0]["spl_db"] for r in rows]),
            ("cone_peak_mm", "excursion.png", [r["drivers"]["w"]["peak_mm"] for r in rows]),
        ]
        if pr:
            items.append(
                ("pr_peak_mm", "excursionPR.png", [r["drivers"]["pr"]["peak_mm"] for r in rows])
            )
        result[tag] = {}
        for label, file, values in items:
            win = curve(folder, file, f, blue=not pr)
            pred = np.array(values)
            cols[tag + "_win_" + label], cols[tag + "_ac_" + label] = win, pred
            result[tag][label] = dict(rms=rms(pred - win), max_abs=float(np.max(abs(pred - win))))
            if pr:
                for kind, y in (("win", win), ("ac", pred)):
                    lo, hi = {
                        "cone_peak_mm": (65, 105),
                        "spl_db": (24, 38),
                        "pr_peak_mm": (50, 90),
                    }[label]
                    result[tag][label][kind + "_hz_value"] = extremum(
                        f, y, lo, hi, minimum=label != "pr_peak_mm"
                    )
    table(out / "peerless.csv", **cols)
    return result


def bass_reflex(out):
    def tuning(m, save=False):
        rows = calc(m, out if save else None, "satori")
        # Identical voltage drive. The two coils share a pressure node.
        ze = 1 / (1 / zcoil(rows, "upper") + 1 / zcoil(rows, "lower"))
        if save:
            table(out / "satori.csv", hz=f, parallel_impedance_ohm=abs(ze))
        return extremum(f, abs(ze), 26, 50, minimum=True)[0]

    f = np.arange(10.0, 100.01, 0.05)
    model = satori(f)
    base = tuning(model, True)
    check = [tuning(satori(f, other_l=v, inlet_r=u)) for v in (0.0, 3.0) for u in (0.4, 0.85)]
    return dict(
        author_approx_hz=35,
        predicted_hz=base,
        net_l=model["nodes"]["box"],
        scenario_range_hz=[min(check), max(check)],
    )


def trace(data):
    f, m, p = zip(*data)
    return dict(kind="zma", hz=list(f), ohm=list(m), phase_deg=list(p))


def advanced_driver(a):
    # Speakerbench manual's ADV equations. l3 is the alternative +3 dB estimate.
    return dict(
        front="front",
        back="rear",
        sd_cm2=104,
        re_ohm=a["re"],
        bl_Tm=a["bl"],
        mmd_g=a["mms"],
        cms_mm_N=a["c0"],
        rms_Ns_m=a["r0"],
        creep_beta=a["beta"],
        creep_hz=1.5 * a["fs"],
        le_mH=a["leb"],
        l2_mH=a["le"],
        r2_ohm=a["rss"],
        ke_ohm_sqrt_s=a["ke"],
    )


def fit_creep(free_f, loaded_f, free, loaded, mass, initial, cutoff):
    """Independent two-trace fit using only the training pair and specified cutoff."""
    fa, fb = free_f <= cutoff, loaded_f <= cutoff
    z = np.r_[free[fa], loaded[fb]]
    s = 2j * np.pi * np.r_[free_f[fa], loaded_f[fb]]
    corner = 1.5 * initial["ts"]["fs_hz"]
    weights = np.r_[np.zeros(fa.sum()), np.full(fb.sum(), mass)]

    def residual(p):
        re, leb, le, rss, ke, bl, m, c0, r0, beta = p
        coil = re + s * leb * 0.001 + 1 / (1 / rss + 1 / (s * le * 0.001) + 1 / (ke * np.sqrt(s)))
        compliance = c0 * 0.001 * (1 + beta * np.log(1 + 2 * np.pi * corner / s))
        mech = s * (m + weights) * 0.001 + r0 + 1 / (s * compliance)
        err = (coil + bl**2 / mech - z) / abs(z)
        return np.array([err.real, err.imag]).ravel()

    w = initial["design"]["drivers"]["woofer"]
    p0 = [
        w["re_ohm"],
        0.1,
        1.0,
        100.0,
        0.05,
        w["bl_Tm"],
        w["mmd_g"],
        w["cms_mm_N"],
        w["rms_Ns_m"],
        0.1,
    ]
    fit = least_squares(
        residual,
        p0,
        x_scale="jac",
        loss="soft_l1",
        f_scale=0.01,
        bounds=(1.0e-6, [100, 10, 20, 1.0e4, 1, 100, 500, 50, 100, 1]),
        max_nfev=500,
    )
    if not fit.success:
        raise ValueError(fit.message)
    re, leb, le, rss, ke, bl, m, c0, r0, beta = fit.x
    return dict(
        w,
        re_ohm=re,
        le_mH=leb,
        l2_mH=le,
        r2_ohm=rss,
        ke_ohm_sqrt_s=ke,
        bl_Tm=bl,
        mmd_g=m,
        cms_mm_N=c0,
        rms_Ns_m=r0,
        creep_beta=beta,
        creep_hz=corner,
    )


def seas(folder, out):
    data = json.loads((folder / "Z_L16RNX.json").read_text())
    adv = json.loads((folder / "ADV_L16RNX.json").read_text())
    traces = [data[f"z{i}"] for i in range(3)]
    grids = [np.array(t)[:, 0] for t in traces]
    if (
        not all(len(g) == 386 and np.all(np.diff(g) > 0) for g in grids)
        or data["m1"] != 8.017
        or data["m2"] != 16.048
    ):
        raise ValueError("unexpected Speakerbench fixture")
    z = [np.array([m * np.exp(1j * np.deg2rad(p)) for _, m, p in t]) for t in traces]
    result = {}
    for hold in (0, 1, 2):
        f = grids[hold]
        mass = data.get(f"m{hold}", 0.0)
        columns = dict(hz=f, measured_ohm=abs(z[hold]), measured_deg=np.angle(z[hold], deg=True))
        record = dict(added_g=mass)
        cases = {}
        if hold:
            train = 3 - hold
            train_g = data[f"m{train}"]
            record["train_g"] = train_g
            for suffix, cutoff in [("", 1000), ("_wide", 20000)]:
                fit = fit_ts(
                    trace(traces[0]),
                    trace(traces[train]),
                    sd_cm2=104,
                    air_mass_g=0,
                    added_mass_g=train_g,
                    band_hz=(10, cutoff),
                    lr2=True,
                )
                record["lr2" + suffix + "_warnings"] = fit["warnings"]
                cases["lr2" + suffix] = fit["design"]["drivers"]["woofer"]
                cases["creep" + suffix] = fit_creep(
                    grids[0], grids[train], z[0], z[train], train_g, fit, cutoff
                )
        cases["published"] = advanced_driver(adv)
        for tag, w in cases.items():
            m = suspended(w, f, mass)
            pred = zcoil(calc(m, out, f"seas-{hold}-{tag}"), "woofer")
            columns[tag + "_ohm"], columns[tag + "_deg"] = abs(pred), np.angle(pred, deg=True)
            metrics = {"driver": w}
            if tag.startswith("creep") and w["r2_ohm"] >= 9999:
                metrics["warning"] = (
                    "Shunt resistance at upper bound. Individual coil terms uncertain."
                )
            for label, idx in (("bass", f <= 100), ("band", f <= 1000), ("upper", f > 1000)):
                err = pred[idx] - z[hold][idx]
                metrics[label] = dict(
                    n=int(idx.sum()),
                    complex_rms_pct=100 * rms(err / z[hold][idx]),
                    rms_ohm=rms(err),
                    phase_rms_deg=rms(np.angle(pred[idx] / z[hold][idx], deg=True)),
                )
            for key, vec in (("observed", z[hold]), ("prediction", pred)):
                metrics[key + "_peak_hz_ohm"] = extremum(f, abs(vec), 15.0, 80.0)
            record[tag] = metrics
        table(out / f"seas-{hold}.csv", **columns)
        result[str(hold)] = record
    return result


def check(result):
    """Regression bounds with margin for different image resampling and optimizers."""
    for hold in ("1", "2"):
        r = result["seas"][hold]
        if not (
            r["creep"]["band"]["complex_rms_pct"] < 2.2
            and r["creep_wide"]["upper"]["complex_rms_pct"] < 3.2
        ):
            raise ValueError(f"SEAS loaded sweep {hold} did not reproduce")
    tl = result["dayton"]
    if not (
        tl["calibrated"]["measured_high_rms_ohm"] < 0.3
        and tl["nominal"]["measured_high_rms_ohm"] < 0.85
        and tl["calibrated"]["cone"]["measured_shape_rms_db"] < 1.5
        and tl["calibrated"]["end"]["measured_shape_rms_db"] < 1.8
    ):
        raise ValueError("Check CLIO trace registration and line calibration")
    pr = result["peerless"]["passive"]
    if not (
        pr["spl_db"]["rms"] < 0.4
        and pr["cone_peak_mm"]["rms"] < 0.03
        and pr["pr_peak_mm"]["rms"] < 0.025
    ):
        raise ValueError("Check WinISD scales and colours")
    if not 37.5 < result["satori"]["predicted_hz"] < 37.8:
        raise ValueError("Unexpected change in nominal reflex tuning")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, default=Path("build/inputs"))
    parser.add_argument("--out", type=Path, default=Path("build/replication"))
    parser.add_argument("--fetch", action="store_true", help="download missing public inputs")
    args = parser.parse_args()
    p = args.out
    p.mkdir(parents=True, exist_ok=True)
    dump(p / "sources.json", inputs(args.inputs, args.fetch))
    result = dict(
        dayton=transmission_line(args.inputs, p),
        peerless=enclosures(args.inputs, p),
        satori=bass_reflex(p),
        seas=seas(args.inputs, p),
    )
    dump(p / "results.json", result)
    check(result)
    print(p / "results.json")


if __name__ == "__main__":
    main()
