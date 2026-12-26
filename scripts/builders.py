"""Build a folded line and a two-sided cabinet with illustrative driver values."""

import json

import acusim
from acusim.design import add_cabinet, add_line, piston_mass_g, ts_driver


def folded():
    project = {"nodes": {"throat": 0.6}, "outlets": {"mouth": {"area_cm2": 150}}}
    path = [(0, 0, 0), (0, 0, 400), (130, 0, 400), (130, 0, 0), (130, 0, -120)]
    tap = add_line(
        project,
        "fold",
        "throat",
        "mouth",
        path,
        [75, 90, 90, 100, 150],
        shape="exponential",
        loss_Np_m=0.08,
    )
    woofer = ts_driver(
        tap[0],
        tap[3],
        fs_hz=52,
        qes=0.44,
        qms=4.2,
        vas_l=10.4,
        re_ohm=5.8,
        sd_cm2=100,
        le_mH=0.35,
        air_mass_g=2 * piston_mass_g(100),
    )
    project["drivers"] = {"woofer": woofer}
    project["sweep"] = {"start_hz": 80, "stop_hz": 160, "points": 81}
    project["goal"] = {
        "vary": {"ducts.fold_3.length_mm": [75, 200], "nodes.throat": [0.2, 2]},
        "target_db": 92,
        "max_peak_mm": 4,
        "budget": 64,
    }
    return project


def opposed():
    project = {
        "nodes": {"box": 5, "left": 0, "right": 0},
        "hz": [80, 160],
        "angles_deg": [[0, 0], [90, 0], [180, 0]],
    }
    spec = dict(fs_hz=58, qes=0.52, qms=4, vas_l=6, re_ohm=6, sd_cm2=100, air_mass_g=1.1)
    project["drivers"] = {name: ts_driver(name, "box", **spec) for name in ("left", "right")}
    add_cabinet(
        project,
        (150, 200, 200),
        (3, 4, 4),
        {"left": ("-x", 1, 1, 2, 2), "right": ("+x", 1, 1, 2, 2)},
    )
    return project


if __name__ == "__main__":
    winner = acusim.optimize(folded())
    print(
        json.dumps(
            {
                "folded": winner["best"],
                "settings": winner["values"],
                "opposed": acusim.simulate(opposed(), summary=True)["summary"],
            },
            indent=2,
        )
    )
