"""Size a sealed or vented rectangular cabinet and emit a native Acusim design."""
import argparse
import json
import math
from pathlib import Path
import sys

from . import validate
from .design import ts_driver


def _check(obj, required, optional=()):
    if not isinstance(obj, dict):
        raise ValueError("expected an object")
    missing = set(required) - obj.keys()
    extra = obj.keys() - set(required) - set(optional)
    if missing or extra:
        raise ValueError(f"missing fields {sorted(missing)}, unexpected fields {sorted(extra)}")


def _number(value, *, zero=False):
    if (type(value) not in (float, int) or not 0 <= value <= 1e9 or
            not zero and value == 0):
        raise ValueError("invalid physical dimension or parameter")
    return value


def _sealed(ts, qts, request):
    _check(request, (), ("qtc", "net_l"))
    if len(request) != 1:
        raise ValueError("specify either qtc or net_l")
    if "qtc" in request:
        qtc = _number(request["qtc"])
        if qtc <= qts:
            raise ValueError("sealed qtc must exceed the driver's qts")
        net = ts["vas_l"]/((qtc/qts)**2 - 1)
    else:
        net = _number(request["net_l"])
        qtc = qts*math.sqrt(1 + ts["vas_l"]/net)
    fc = ts["fs_hz"]*qtc/qts
    # Positive solution for (F3 / Fc)^2 at half the midband power.
    a = 1/qtc**2 - 2
    f3 = fc*math.sqrt((a+math.hypot(a, 2))/2)
    return dict(type="sealed", qts=qts, qtc=qtc, net_l=net, fc_hz=fc, f3_hz=f3)


def _vented(c, qts, request, wall):
    _check(request, ("net_l", "fb_hz", "count", "diameter_mm", "end_correction_mm"),
           ("tube_wall_mm",))
    net, fb, diameter, correction = (_number(request[k]) for k in
                                      ("net_l", "fb_hz", "diameter_mm", "end_correction_mm"))
    count = request["count"]
    if type(count) is not int or not 1 <= count <= 62:
        raise ValueError("count must be an integer in [1,62]")
    outer = diameter + 2*_number(request.get("tube_wall_mm", 0), zero=True)
    area = math.pi*(diameter*.0005)**2
    effective = 1000*count*area*(c/(math.tau*fb))**2/(net*.001)
    exterior = 4*diameter/(3*math.pi)
    physical = effective-correction
    if correction < exterior:
        raise ValueError("total correction must include the baffled exterior radiation load")
    if physical < wall:
        raise ValueError("physical port is shorter than the baffle thickness")
    # Only the length behind the front panel removes chamber volume.
    volume = count*math.pi*(outer/2)**2*(physical-wall)/1e6
    return dict(type="vented", qts=qts, net_l=net, fb_hz=fb, count=count,
                diameter_mm=diameter, outer_diameter_mm=outer, area_cm2=area*1e4,
                effective_mm=effective, physical_mm=physical, duct_mm=effective-exterior,
                end_correction_mm=correction, exterior_correction_mm=exterior,
                port_displacement_l=volume)


def design_box(spec):
    """Build a design, alignment report and six-panel butt-joint cut list from JSON."""
    _check(spec, ("ts", "cabinet"), ("sealed", "vented"))
    if ("sealed" in spec) == ("vented" in spec):
        raise ValueError("choose sealed or vented")
    ts, cabinet = spec["ts"], spec["cabinet"]
    _check(cabinet, ("width_mm", "height_mm", "wall_mm", "displacement_l"), ("material",))
    width, height, wall = (_number(cabinet[k]) for k in ("width_mm", "height_mm", "wall_mm"))
    displaced = _number(cabinet["displacement_l"], zero=True)
    material = cabinet.get("material", "unspecified")
    if not isinstance(material, str) or not material.strip():
        raise ValueError("expected a material name")
    iw, ih = width-2*wall, height-2*wall
    required = ("fs_hz", "qes", "qms", "vas_l", "sd_cm2", "re_ohm", "air_mass_g")
    optional = ("le_mH", "rho", "c", "volts")
    passthrough = ("xmax_mm", "l2_mH", "r2_ohm")
    _check(ts, required, optional+passthrough+("qts", "mms_g"))
    driver = ts_driver("front", "box", **{k:ts[k] for k in required+optional if k in ts})
    driver.update({k:ts[k] for k in passthrough if k in ts})
    qts = 1/(1/ts["qms"]+1/ts["qes"])
    c = ts.get("c", 343)
    warnings = []
    for key, inferred in (("qts", qts), ("mms_g", driver["mmd_g"]+ts["air_mass_g"])):
        if key in ts and not math.isclose(_number(ts[key]), inferred, rel_tol=.01):
            warnings.append(f"Supplied {key} differs by over 1% from the derived value {inferred:g}.")
    if "vented" in spec:
        alignment = _vented(c, qts, spec["vented"], wall)
    else:
        alignment = _sealed(ts, qts, spec["sealed"])

    net = alignment["net_l"]
    gross = net + displaced + alignment.get("port_displacement_l", 0)
    piston = 20*math.sqrt(ts["sd_cm2"]/math.pi)
    outer, count = alignment.get("outer_diameter_mm", 0), alignment.get("count", 0)
    if iw <= max(piston, count*outer) or ih <= piston+outer:
        raise ValueError("front panel too small for the effective piston and one row of ports")
    depth = gross*1e6/(iw*ih)
    cuts = [
        dict(panels=["front", "back"], size_mm=[width, height]),
        dict(panels=["left", "right"], size_mm=[depth, height]),
        dict(panels=["top", "bottom"], size_mm=[iw, depth]),
    ]
    box = dict(material=material, thickness_mm=wall, cut_list=cuts,
               outside_mm=[width, height, depth+2*wall], inside_mm=[iw, ih, depth],
               gross_l=gross, non_port_displacement_l=displaced)
    nodes = {"box": net, "front": 0}
    outlets = {"front": dict(area_cm2=ts["sd_cm2"], xyz_mm=[0, 0, 0])}
    center = alignment.get("fb_hz", alignment.get("fc_hz"))
    model = dict(name=f"{alignment['type'].capitalize()} box, {net:.2f} L",
                 notes="Ideal T/S sizing. Verify actual cutouts, basket, tube and brace clearances.",
                 air=dict(c=c, rho=ts.get("rho", 1.204)), nodes=nodes,
                 drivers={"woofer": driver}, outlets=outlets,
                 sweep=dict(start_hz=min(center, ts["fs_hz"])/4,
                            stop_hz=6*max(center, ts["fs_hz"]), points=301))
    if count:
        gap = depth-(alignment["physical_mm"]-wall)
        box["port_rear_gap_mm"] = gap
        if gap <= 0:
            raise ValueError("straight ports reach the rear panel, change cabinet or port dimensions")
        if gap < alignment["diameter_mm"]:
            warnings.append("Rear clearance below one bore diameter. Check inlet loading.")
        spacing = (ih-piston-outer)/3
        outlets["front"]["xyz_mm"][1] = (outer+spacing)/2
        model["ducts"] = {}
        for i in range(count):
            name = f"port{i+1}"
            position = [(i+.5-count/2)*iw/count, -(piston+spacing)/2, 0]
            nodes[name] = 0
            outlets[name] = dict(area_cm2=alignment["area_cm2"], xyz_mm=position)
            model["ducts"][name] = {"from":"box", "to":name, "area_cm2":alignment["area_cm2"],
                                    "length_mm":alignment["duct_mm"]}
        model["notes"] += (f" Physical length {alignment['physical_mm']:g} mm including baffle."
                           " Acoustic ducts add the inner correction only.")
    warnings += validate(model)["warnings"]
    return dict(design=model, alignment=alignment, cabinet=box, warnings=warnings)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", help="JSON file or - for stdin")
    parser.add_argument("--design-only", action="store_true")
    args = parser.parse_args()
    try:
        raw = sys.stdin.read() if args.input == "-" else Path(args.input).read_text(encoding="utf-8")
        result = design_box(json.loads(raw))
        print(json.dumps(result["design"] if args.design_only else result, allow_nan=False))
    except (ValueError, KeyError, TypeError, OSError, ArithmeticError) as err:
        print(json.dumps({"error": str(err)}), file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
