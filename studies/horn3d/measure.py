"""Reconstruct Keele's HR6040 and HR9040 sketches. See README for approximations."""

import csv
import itertools
import math
import time
from pathlib import Path

import acusim as ac

ROOT = Path(__file__).resolve().parent
MODELS = {"HR6040": (60, 828.0, 577.0, 236.0), "HR9040": (90, 1003.0, 560.0, 165.0)}
with (ROOT / "keele.csv").open() as f:
    DATA = list(csv.DictReader(f))


def stations(model, count):
    angle, _, length, join = MODELS[model]
    theta = math.radians(angle / 2)
    beta = math.tau * 360 / 343000

    def size(z):
        return math.pi * (33.02 / 2) ** 2 * (math.cosh(beta * z) + 0.6 * math.sinh(beta * z)) ** 2

    # Match the nominal contour angles before the lip flare.
    pole = 14

    def span(z):
        return 2 * theta * (z + pole)

    # Estimate the clear height between the inner lips. The dimension
    # line spans both flanges, approximately 15 mm per end.
    clear_height = 432 - 2 * 15

    def height(z):
        if z <= join:
            return size(z) / span(z)
        v = height(join) + 2 * (z - join) * math.tan(math.radians(20))
        flare = max(0, (z - 0.8 * length) / (0.2 * length))
        return v + flare * (
            clear_height - height(join) - 2 * (length - join) * math.tan(math.radians(20))
        )

    # Interior edges read from Fig. 19. Coordinates relative to the flange
    # centre, in drawing units. The flange stands proud of the clear opening.
    # Each pair is (axial distance, half span). Normalize by the
    # length of the printed centre line in the same units.
    if angle == 60:
        axial = 330
        xy = [(187, 112), (203, 125), (218, 143), (229, 164), (238, 188), (245, 224)]
    else:
        axial = 305
        xy = [(106, 108), (119, 123), (130, 145), (141, 172), (150, 209), (158, 255)]
    contour = []
    for x, y in xy:
        depth = x * length / axial + pole
        side = y * length / axial
        contour.append((math.hypot(depth, side) - pole, math.atan2(side, depth)))
    contour = [(d * length / contour[-1][0], ang) for d, ang in contour]
    contour[0] = (contour[0][0], theta)

    def half_angle(z):
        if z <= contour[0][0]:
            return theta
        for (z0, a), (z1, b) in itertools.pairwise(contour):
            if z <= z1:
                return a + (b - a) * (z - z0) / (z1 - z0)
        return contour[-1][1]

    rows = [[0, 33.02, 33.02, 2]]
    for i in range(count):
        z = 12.7 + (length - 12.7) * (i / (count - 1)) ** 1.25
        w = 2 * (pole + z) * math.sin(half_angle(z))
        rows.append([z, w, height(z), 0])
    return rows


def project(model, n, axial, thickness=7):
    rows = stations(model, axial)
    d = ac.example("horn3d")
    d.pop("goal")
    d["nodes"]["rear"] = 2
    d["name"] = model + " approximate geometry"
    d["notes"] = "Acoustic fixture. Synthetic motor divides out in the normalized pressure cuts."
    area = math.pi * 1.651**2
    d["outlets"]["throat"]["area_cm2"] = d["drivers"]["mid"]["sd_cm2"] = area
    d["horn3d"] = {"sections_mm": rows, "cells": n, "shell_mm": thickness}
    surf = ac.horn_mesh(d)
    d["horn3d"] = surf
    length = rows[-1][0]
    # Curve the transverse edges about the rear flange. The actual drawings
    # give only the two centre-plane sections.
    for v in surf["vertices_mm"]:
        x, y, z = v
        s = z + length
        if s > 12:
            radius = s + 14
            # Blend into the circular sector after the straight inlet. Use
            # equal angular stations on each transverse arc.
            w = min(1.0, (s - 12) / 75)
            half = next(r[1] / 2 for r in rows if abs(r[0] - s) < 1e-6)
            # Map inner and outer arcs separately, including the shared lip.
            yhalf = next(r[2] / 2 for r in rows if abs(r[0] - s) < 1e-6)
            if abs(x) > half + 1e-8 or abs(y) > yhalf + 1e-8:
                half += thickness
            x = (1 - w) * x + w * radius * math.sin(math.asin(min(1.0, half / radius)) * x / half)
            v[0] = x
            z -= w * (radius - math.sqrt(max(0.0, radius**2 - x * x)))
        v[2] = z + length
    return d


def width(levels):
    for i, y in enumerate(levels[1:], 1):
        if y <= -6:
            return 2 * (i - 1 + (levels[i - 1] + 6) / (levels[i - 1] - y))
    return None


def measure(model, n, axial, thickness=7, bands=1):
    d = project(model, n, axial, thickness)
    del d["angles_deg"]
    radius = 3500 + MODELS[model][2]
    d["points_mm"] = []
    for plane in range(2):
        for deg in range(121):
            x = radius * math.sin(math.radians(deg))
            d["points_mm"].append(
                [
                    x if plane == 0 else 0,
                    x if plane == 1 else 0,
                    radius * math.cos(math.radians(deg)),
                ]
            )
    d["threads"] = 3
    d["hz"] = [
        int(r["hz"]) * 2 ** (((i + 0.5) / bands - 0.5) / 3) for r in DATA for i in range(bands)
    ]
    response = ac.simulate(d)
    output = []
    for k, item in enumerate(DATA):
        band = response["samples"][k * bands : (k + 1) * bands]
        row = {"hz": int(item["hz"])}
        for j, axis in enumerate("hv"):
            power = [0] * 121
            for sample in band:
                # Equal acoustic energy per octave of input volume velocity.
                flow = complex(*sample["outlets_m3_s"]["throat"])
                for idx, field in enumerate(sample["fields"][121 * j : 121 * (j + 1)]):
                    power[idx] += abs(complex(*field["pa"]) / flow) ** 2
            levels = [10 * math.log10(y / power[0]) for y in power]
            row[axis] = width(levels)
            row[axis + "_ref"] = int(item[model + "_" + axis])
            row[axis + "_db"] = levels
        row["z"] = band[bands // 2]["horn"]["z_normalized"]
        output.append(row)
    return response["horn"], output


if __name__ == "__main__":
    import sys

    for m in MODELS:
        start = time.perf_counter()
        info, out = measure(m, *(list(map(int, sys.argv[1:])) or [10, 20]))
        print(m, info, round(time.perf_counter() - start, 1), flush=True)
        for o in out:
            print(
                o["hz"],
                o["h_ref"],
                round(o["h"] or 0, 1),
                o["v_ref"],
                round(o["v"] or 0, 1),
                [round(x, 3) for x in o["z"]],
                flush=True,
            )
