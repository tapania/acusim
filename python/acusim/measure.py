"""Read, write and compare FRD/ZMA traces, or fit a driver from two ZMA sweeps."""

import argparse
import cmath
from copy import deepcopy
import json
import math
from pathlib import Path
import re
import sys

from . import example, simulate, validate
from .compare import compare
from .design import ts_driver

__all__ = ["read_trace", "write_trace", "simulate_trace", "compare_frd", "fit_ts"]
_MAG = {"frd": "spl_db", "zma": "ohm"}


def _columns(trace):
    kind = trace["kind"]
    if kind not in _MAG:
        raise ValueError("trace kind must be frd or zma")
    keys = ["hz", _MAG[kind]]
    if "phase_deg" in trace:
        keys.append("phase_deg")
    columns = [trace[k] for k in keys]
    if not len(columns[0]) or any(len(col) != len(columns[0]) for col in columns):
        raise ValueError("expected equally sized, nonempty trace columns")
    prev = 0.
    for row in zip(*columns):
        if not all(math.isfinite(x) for x in row) or row[0] <= prev:
            raise ValueError("need finite values and strictly increasing positive Hz")
        if kind == "zma" and row[1] <= 0:
            raise ValueError("impedance magnitude must be positive")
        prev = row[0]
    return columns


def read_trace(path, *, kind=None):
    """Read Hz, dB SPL or ohms, and optional phase in degrees. Never invent phase."""
    path = Path(path)
    suffix = path.suffix[1:].lower()
    kind = kind or suffix
    if suffix in _MAG and kind != suffix:
        raise ValueError("extension and requested trace kind differ")
    if kind not in _MAG:
        raise ValueError("specify frd or zma for a nonstandard file extension")
    cols = None
    with path.open(encoding="utf-8-sig") as src:
        for i, raw in enumerate(src, 1):
            line = re.split(r"//|[#!*]", raw, maxsplit=1)[0].strip()
            if not line or line.startswith(";"):
                continue
            if cols is None and re.match(r"(?i)(freq(?:uency)?|hz)\b", line):
                continue
            parts = re.split(r"\s*[,;]\s*|\s+", line)
            if len(parts) not in (2, 3) or cols is not None and len(parts) != len(cols):
                raise ValueError(f"{path}:{i}: expected a consistent two or three columns")
            try:
                row = [float(v) for v in parts]
            except ValueError as exc:
                raise ValueError(f"{path}:{i}: invalid numeric row") from exc
            if cols is None:
                cols = [[] for _ in row]
            for col, value in zip(cols, row):
                col.append(value)
    if cols is None:
        raise ValueError(f"{path}: empty trace")
    trace = dict(kind=kind, **dict(zip(("hz", _MAG[kind], "phase_deg"), cols)))
    _columns(trace)
    return trace


def write_trace(path, trace):
    """Save a validated trace as headerless tab-separated columns, preserving phase."""
    path = Path(path)
    columns = _columns(trace)
    suffix = path.suffix[1:].lower()
    if suffix in _MAG and suffix != trace["kind"]:
        raise ValueError("extension and trace kind differ")
    with path.open("w", encoding="ascii", newline="") as out:
        for row in zip(*columns):
            out.write("\t".join(format(x, ".17g") for x in row) + "\n")


def simulate_trace(design, *, probe=None, driver=None):
    """FRD for one pressure probe, or ZMA at one coil with other sources shorted."""
    if driver is not None:
        if probe is not None:
            raise ValueError("choose a pressure probe or a driver")
        validate(design)
        design = deepcopy(design)
        if driver not in design["drivers"] or design["drivers"][driver]["bl_Tm"] <= 0:
            raise ValueError("choose an active driver for ZMA")
        for name, d in design["drivers"].items():
            if d["bl_Tm"] > 0:
                for key in ("delay_ms", "sos", "fs_hz", "filter", "cutoff_hz"):
                    d.pop(key, None)
                d["volts"] = int(name == driver)
        # Drive settings in goal.vary no longer apply to this test fixture.
        design.pop("goal", None)
    result = simulate(design)
    rows = result["samples"]
    if driver is not None:
        z = [r["drivers"][driver]["z_ohm"] for r in rows]
        if any(v is None for v in z):
            raise ValueError("undefined terminal impedance at zero current")
        values = [complex(*v) for v in z]
        trace = dict(kind="zma", ohm=[abs(v) for v in values])
    else:
        probe = 0 if probe is None else probe
        if isinstance(probe, str):
            probe = result.get("probes", []).index(probe)
        if not 0 <= probe < len(rows[0]["fields"]):
            raise ValueError("invalid probe index")
        fields = [r["fields"][probe] for r in rows]
        values = [complex(*v["pa"]) for v in fields]
        trace = dict(kind="frd", spl_db=[v["spl_db"] for v in fields])
    trace.update(hz=[r["hz"] for r in rows],
                 phase_deg=[math.degrees(cmath.phase(v)) for v in values])
    _columns(trace)
    return trace


def compare_frd(design, trace, *, probe=0, trim_db=0.):
    """Compare calibrated FRD magnitude with a model, keeping the absolute offset."""
    _columns(trace)
    if trace["kind"] != "frd":
        raise ValueError("acoustic comparison requires FRD")
    return compare(design, zip(trace["hz"], trace["spl_db"]), probe=probe, trim_db=trim_db)


def _sweep(trace, band, np):
    cols = _columns(trace)
    if trace["kind"] != "zma" or len(cols) != 3:
        raise ValueError("fitting requires three-column ZMA including measured phase")
    f, mag, deg = np.asarray(cols, dtype=float)
    mask = (f >= band[0]) & (f <= band[1])
    if mask.sum() < 12:
        raise ValueError("need at least twelve points per sweep in the fitting band")
    return f[mask], mag[mask]*np.exp(1j*np.deg2rad(deg[mask]))


def _peak(f, z, np):
    # The real part peaks at motional resonance, unlike |Z| with a rising Le.
    # A three-point median reduces sensitivity to isolated measurement spikes.
    real = np.median(np.stack([z[:-2].real, z[1:-1].real, z[2:].real]), axis=0)
    k = int(real.argmax())+1
    base = float(np.percentile(real, 10))
    if k < 2 or k >= len(f)-2 or base <= 0 or real.max() < 1.08*base:
        raise ValueError("no resolved real-impedance peak, use a band spanning resonance")
    return float(f[k]), base, float(real.max()-base)


def fit_ts(free, loaded, *, sd_cm2, air_mass_g, added_mass_g=None, sealed_l=None,
           band_hz=None, box_l=None, rho=1.204, c=343., lr2=False):
    """Joint complex fit of a free-air sweep and a second known mechanical load.

    Uses a series coil, optional lossy LR-2 branch and one mechanical resonance. The explicit air
    correction affects only the dry mass exported to the simulation.
    """
    try:
        import numpy as np
        from scipy.optimize import least_squares
    except ImportError as exc:
        raise ImportError("fit_ts requires NumPy and SciPy") from exc
    mass = added_mass_g is not None
    if mass == (sealed_l is not None):
        raise ValueError("specify exactly one of added_mass_g and sealed_l")
    if band_hz is None:
        band_hz = (0., math.inf)
    elif (len(band_hz) != 2 or not all(math.isfinite(v) for v in band_hz)
          or not 0 < band_hz[0] < band_hz[1]):
        raise ValueError("band_hz needs two increasing positive frequencies")
    load = added_mass_g if mass else sealed_l
    if not all(0 < x <= 1e9 for x in (load, sd_cm2, rho, c)) or not 0 <= air_mass_g <= 1e9:
        raise ValueError("need positive load, area, density and sound speed and nonnegative air mass")
    sweeps = [_sweep(t, band_hz, np) for t in (free, loaded)]
    (f0, z0), (f1, z1) = sweeps
    fs0, re0, rp0 = _peak(f0, z0, np)
    fs1, _, _ = _peak(f1, z1, np)
    shift0 = (fs0/fs1 if mass else fs1/fs0)**2 - 1
    if shift0 <= 0:
        raise ValueError("wrong or unresolved resonance shift, check load and frequency resolution")
    f, z = np.concatenate((f0, f1)), np.concatenate((z0, z1))
    # One shared motor model. Lambda is added M / Mms for a mass
    # measurement and Vas / Vbox for a sealed air spring.
    loaded_mask = np.arange(len(f)) >= len(f0)
    delta = loaded_mask.astype(float)
    jw_mH = (1j*math.tau*.001)*f
    scale = np.maximum(abs(z), re0)
    # Equal weight per sweep even when the frequency grids differ.
    weight = np.where(loaded_mask, math.sqrt(len(f)/(2*len(f1))),
                      math.sqrt(len(f)/(2*len(f0)))) / scale

    def model(x, jac=False):
        re, le, rp, fs, qms, shift = x[:6]
        a, b = f/fs, fs/f
        direction = a if mass else -b
        ratio = a-b + shift*delta*direction
        denom = 1+1j*qms*ratio
        coil = re + jw_mH*le
        if lr2:
            l2, r2 = x[6:]
            s2 = jw_mH*l2
            coil += r2*s2/(r2+s2)
        if not jac:
            return coil + rp/denom
        slope = -1j*rp/denom**2
        df = -(a+b + shift*delta*abs(direction))/fs
        derivatives = [np.ones(len(f)), jw_mH, 1/denom, slope*qms*df,
                       slope*ratio, slope*qms*delta*direction]
        if lr2:
            derivatives.extend((jw_mH*(r2/(r2+s2))**2, (s2/(r2+s2))**2))
        return np.column_stack(derivatives)

    def stack(x):
        return np.concatenate((x.real, x.imag))

    def jac(x):
        return stack(model(x, True)*weight[:, None])

    le0 = max(.001, float(np.median(z0.imag[-3:]/f0[-3:]))*1000/math.tau)
    start = [re0, le0, rp0, fs0, 4., shift0]
    low = [1e-6, 0., 1e-6, f0[0], .01, 1e-5]
    high = [1e5, 1e4, 1e6, f0[-1], 1000., 1e4]
    if lr2:
        # Seed the shunt loss from the high-frequency real plateau, placing
        # its pole between the motional peak and the end of the sweep.
        r2 = max(.1*re0, float(np.median(z0.real[-3:]))-re0)
        start += [1000*r2/(math.tau*math.sqrt(fs0*f0[-1])), r2]
        low += [1e-6, 1e-6]
        high += [1e4, 1e5]
    # Start with a wider robust loss to capture narrow peaks before clipping
    # large residuals aggressively. A small fixed loss alone can miss high-Q peaks.
    x = np.clip(start, low, high)
    evaluations = 0
    for width in (.2, .005):
        fit = least_squares(lambda x: stack((model(x)-z)*weight), x,
                            jac=jac, bounds=(low, high), x_scale="jac", loss="soft_l1",
                            f_scale=width, ftol=1e-12, xtol=1e-12, gtol=1e-12, max_nfev=300)
        evaluations += int(fit.nfev)
        x = fit.x
    if not fit.success:
        raise ValueError("impedance fit failed to converge")
    re_fit, le, rp, fs, qms, shift = map(float, fit.x[:6])
    loaded_fs = fs/math.sqrt(1+shift) if mass else fs*math.sqrt(1+shift)
    if not f0[0] < fs < f0[-1] or not f1[0] < loaded_fs < f1[-1]:
        raise ValueError("fitted resonance falls outside the measured band")

    # Quantify relative parameter sensitivity separately from agreement with data.
    # Scale Le by at least 0.01 mH so an ideal zero-Le coil is not singular.
    scales = fit.x.copy()
    scales[1] = max(.01, scales[1])
    J = jac(fit.x) * scales
    condition = float(np.linalg.cond(J))
    if not math.isfinite(condition) or condition > 1e9:
        raise ValueError("ill-conditioned fit, increase the load or extend the sweep")
    warnings = []
    if condition > 1e4:
        warnings.append("Weak parameter sensitivity. Check frequency coverage and the known load.")
    if abs(loaded_fs/fs-1) < .05:
        warnings.append("Resonance shifted by less than 5%. Repeat with a larger known load.")
    errors = abs(model(fit.x)-z)
    diagnostics = dict(evaluations=evaluations, scaled_jacobian_condition=condition,
                       loaded_fs_hz=loaded_fs, resonance_shift_pct=100*(loaded_fs/fs-1))
    for label, sl in (("free", slice(None, len(f0))), ("loaded", slice(len(f0), None))):
        err = errors[sl]
        rel = err/abs(z[sl])
        peak = int(err.argmax())
        diagnostics[label] = dict(points=len(err), rms_ohm=float(np.sqrt(np.mean(err**2))),
                                  relative_rms_pct=float(100*np.sqrt(np.mean(rel**2))),
                                  worst_ohm=float(err[peak]), worst_hz=float(f[sl][peak]))
        if diagnostics[label]["relative_rms_pct"] > 2:
            warnings.append(f"{label} complex RMS error exceeds 2%. Check leakage, coil losses or outliers.")

    w = math.tau*fs
    vas_factor = rho*c*c*(sd_cm2*1e-4)**2*1000
    if mass:
        mms_g = added_mass_g/shift
        vas_l = vas_factor/(w*w*mms_g*.001)
    else:
        vas_l = sealed_l*shift
        mms_g = 1000*vas_factor/(w*w*vas_l)
    qes = qms*re_fit/rp
    ts = dict(fs_hz=fs, qms=qms, qes=qes, vas_l=vas_l, re_ohm=re_fit,
              le_mH=le, sd_cm2=sd_cm2, air_mass_g=air_mass_g, rho=rho, c=c)
    driver = ts_driver("front", "box", **ts, volts=1.)
    ts.update(qts=1/(1/qms+1/qes), mms_g=mms_g)
    if lr2:
        l2, r2 = map(float, fit.x[6:])
        pole = r2*1000/(math.tau*l2)
        diagnostics["lr2_pole_hz"] = pole
        if not f.min() < pole < f.max():
            warnings.append("LR-2 pole outside the measured band. Extend the sweep or omit LR-2.")
        ts.update(l2_mH=l2, r2_ohm=r2)
        driver.update(l2_mH=l2, r2_ohm=r2)
    method = "added_mass_g" if mass else "sealed_l"
    volume = vas_l if box_l is None else box_l
    if not 0 < volume <= 1e9:
        raise ValueError("choose a positive design box volume")
    design = dict(name="Measured driver in a sealed box", air=dict(rho=rho, c=c),
                  notes=f"Joint ZMA fit, {method}={load:g}. Air mass removed {air_mass_g:g} g. "
                        f"Illustrative 1 V RMS sealed test, net air volume {volume:g} L.",
                  drivers={"woofer": driver}, nodes={"front": 0, "box": volume},
                  outlets={"front": {"area_cm2": sd_cm2}},
                  sweep={"start_hz": .25*fs, "stop_hz": 6*fs, "points": 241})
    validate(design)
    return dict(method=method, load=load, ts=ts, design=design, diagnostics=diagnostics, warnings=warnings)


def _design(source):
    if source.startswith("@"):
        return example(source[1:])
    return json.loads(Path(source).read_text(encoding="utf-8"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    read = sub.add_parser("read", help="convert FRD/ZMA to JSON")
    read.add_argument("trace")
    read.add_argument("--kind", choices=list(_MAG))
    write = sub.add_parser("write", help="convert a JSON trace to FRD/ZMA")
    write.add_argument("trace")
    write.add_argument("output")
    export = sub.add_parser("export", help="simulate an FRD probe or a one-coil ZMA")
    export.add_argument("design")
    export.add_argument("output")
    select = export.add_mutually_exclusive_group()
    select.add_argument("--driver")
    select.add_argument("--probe")
    check = sub.add_parser("compare", help="compare measured FRD magnitude with a prediction")
    check.add_argument("design")
    check.add_argument("trace")
    check.add_argument("--probe", default="0")
    check.add_argument("--trim-db", type=float, default=0.)
    fit = sub.add_parser("fit", help="fit two measured ZMA traces to a driver")
    fit.add_argument("free")
    fit.add_argument("loaded")
    fit.add_argument("--sd-cm2", type=float, required=True)
    fit.add_argument("--air-mass-g", type=float, required=True)
    load = fit.add_mutually_exclusive_group(required=True)
    load.add_argument("--added-mass-g", type=float)
    load.add_argument("--sealed-l", type=float)
    fit.add_argument("--box-l", type=float)
    fit.add_argument("--lr2", action="store_true", help="fit an extra parallel L2/R2 coil branch")
    fit.add_argument("--band-hz", type=float, nargs=2)
    fit.add_argument("--design-only", action="store_true")
    args = parser.parse_args()
    try:
        if args.action == "read":
            result = read_trace(args.trace, kind=args.kind)
        elif args.action == "fit":
            result = fit_ts(read_trace(args.free, kind="zma"), read_trace(args.loaded, kind="zma"),
                            sd_cm2=args.sd_cm2, air_mass_g=args.air_mass_g,
                            added_mass_g=args.added_mass_g, sealed_l=args.sealed_l,
                            band_hz=args.band_hz, box_l=args.box_l, lr2=args.lr2)
            if args.design_only:
                if result["warnings"]:
                    raise ValueError("fit has warnings, inspect complete fit before using its design")
                result = result["design"]
        else:
            if args.action == "write":
                trace = json.loads(Path(args.trace).read_text(encoding="utf-8"))
            else:
                probe = args.probe
                if probe is not None and probe.isdigit():
                    probe = int(probe)
                design = _design(args.design)
                if args.action == "compare":
                    result = compare_frd(design, read_trace(args.trace, kind="frd"),
                                         probe=probe, trim_db=args.trim_db)
                else:
                    trace = simulate_trace(design, probe=probe, driver=args.driver)
            if args.action != "compare":
                write_trace(args.output, trace)
                result = dict(path=args.output, kind=trace["kind"], points=len(trace["hz"]))
        print(json.dumps(result, allow_nan=False))
    except (ValueError, KeyError, TypeError, ImportError, OSError, ArithmeticError) as err:
        print(json.dumps({"error": str(err)}), file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
