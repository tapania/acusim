"""Reproduce the two-mesh gradient speaker experiment and README figure."""
from copy import deepcopy
import json
import math
from pathlib import Path
import sys

import acusim
from acusim.design import add_cabinet


def measure(design, n):
    d = deepcopy(design)
    del d["bem"], d["outlets"], d["sweep"]
    d.update(hz=[98, 111, 125, 143, 169, 185, 203], threads=3,
             angles_deg=[[a, 0] for a in range(-180, 181, 5)])
    add_cabinet(d, (160, 200, 360), (n, n, n),
                {key: (face, n//4, n//4, n//2, n//2)
                 for key, face in [("front", "+z"), ("rear", "-z")]})
    # Keep the search targets on their original directions for the holdout score.
    d["angles_deg"] = [[0, 0], [180, 0], [90, 0]] + d["angles_deg"]
    return acusim.simulate(d)


def rejection(data):
    return [s["fields"][0]["spl_db"] - s["fields"][1]["spl_db"] for s in data["samples"]]


def plot(data, path):
    parts = ['<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="460" viewBox="0 0 1000 460">',
             '<title>Predicted gradient bass array radiation at one metre</title>',
             '<rect width="100%" height="100%" rx="14" fill="#101e2b"/>',
             '<g font-family="DejaVu Sans, sans-serif" fill="#d0dfeb" font-size="14">']
    def text(x, y, value, anchor="middle", size=14, color="#d0dfeb"):
        parts.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" fill="{color}">{value}</text>')

    def line(points, color="#34495b", width=1):
        coords = " ".join(f"{x:.2f},{y:.2f}" for x, y in points)
        parts.append(f'<polyline points="{coords}" fill="none" stroke="{color}" stroke-width="{width}"/>')

    text(32, 38, "Acusim   /   Gradient bass array", "start", 23, "#ffffff")
    text(966, 37, "768 panels   ·   7 held-out frequencies   ·   1 m", "end")
    text(238, 81, "Horizontal response relative to front")
    text(721, 81, "Sound pressure level by direction")
    for radius in (36, 72, 108, 144):
        parts.append(f'<circle cx="238" cy="254" r="{radius}" stroke="#34495b" fill="none"/>')
    for deg in range(0, 360, 30):
        t = math.radians(deg)
        line([(238, 254), (238+144*math.sin(t), 254-144*math.cos(t))])
    for x, y, label in [(238, 103, "0°"), (404, 258, "90°"), (70, 258, "−90°"), (238, 417, "180°")]:
        text(x, y, label)
    for i in range(1, 4):
        text(238+36*i, 250, str(-24+6*i), size=11)
    text(238, 441, "Radial grid every 6 dB, outer ring 0 dB", size=12)
    rows = data["samples"]
    for row in rows:
        angles = data["angles_deg"][3:]
        points = []
        for angle, field in zip(angles, row["fields"][3:]):
            t = math.radians(angle[0])
            r = max(0, 144+6*(field["spl_db"]-row["fields"][0]["spl_db"]))
            points.append((238+r*math.sin(t), 254-r*math.cos(t)))
        line(points, "#408689", 1.4)
    line(points, "#68efdb", 2)
    text(721, 438, "The brighter polar trace shows 203 Hz.", size=12)
    def x(f):
        return 511+(f-95)*4
    def y(db):
        return 353-(db-65)*9
    for db in range(65, 91, 5):
        line([(511, y(db)), (955, y(db))])
        text(498, y(db)+5, f"{db} dB", "end")
    for f in (100, 125, 150, 175, 200):
        text(x(f), 377, f"{f} Hz")
    for i, (color, label) in enumerate([("#68efdb", "Front"), ("#ffae79", "Rear"), ("#abb6ff", "Side")]):
        points = [(x(row["hz"]), y(row["fields"][i]["spl_db"])) for row in rows]
        line(points, color, 2.5)
        for cx, cy in points:
            parts.append(f'<circle cx="{cx:.2f}" cy="{cy:.2f}" r="4" fill="{color}"/>')
        text(590+i*137, 408, label, size=16, color=color)
    parts.append("</g></svg>")
    path.write_text("\n".join(parts)+"\n", encoding="utf-8")


if __name__ == "__main__":
    result = acusim.optimize(acusim.example("cardioid"))
    coarse, fine = [measure(result["design"], n) for n in (4, 8)]
    a, b = rejection(coarse), rejection(fine)
    print(json.dumps({"settings": result["values"], "frequencies_hz": [s["hz"] for s in fine["samples"]],
                      "coarse_front_minus_back_db": a, "fine_front_minus_back_db": b,
                      "max_change_db": max(abs(i-j) for i, j in zip(a, b))}, indent=2))
    if len(sys.argv) > 1:
        plot(fine, Path(sys.argv[1]))
