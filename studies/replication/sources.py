"""Public inputs for the replication study. Fetch only with explicit --fetch."""

import json
from hashlib import sha256
from urllib.request import urlopen

import numpy as np
from PIL import Image

RUBINO = "https://transmissionlinespeakers.com/wp-content/uploads/"
DEDIEU = (
    "https://raw.githubusercontent.com/DrStef/Electroacoustics/"
    "870129f2bb4fd76b697ae3bc3a1d13a20f1f78e6/Peerless_PR_"
)
URLS = {
    f"fig{i}.jpg": RUBINO + path
    for i, path in enumerate(
        (
            "2020/04/Figura-12a.jpg",
            "2020/04/Figura-12bi-1024x768.jpg",
            "2021/08/WF-vuota-Clio-1.jpg",
            "2021/08/WF-vuota-LT-1-1024x768.jpg",
            "2021/08/END-vuota-Clio.jpg",
            "2021/08/END-vuota-LT-2-1024x768.jpg",
            "2020/04/Figura-21-1024x768.jpg",
        )
    )
}
for key in ("SPL.png", "excursion.png", "excursionPR.png"):
    URLS[key] = DEDIEU + key
for key in ("Z_L16RNX.json", "ADV_L16RNX.json"):
    URLS[key] = "https://speakerbench.com/manual/data/" + key


def inputs(folder, fetch):
    folder.mkdir(parents=True, exist_ok=True)
    records = {}
    for key, url in URLS.items():
        path = folder / key
        if not path.exists():
            if not fetch:
                raise FileNotFoundError(f"Missing {path}. Run with --fetch or supply {url}")
            with urlopen(url, timeout=30) as r:
                data = r.read(8_000_000)
            if key.endswith(".json"):
                json.loads(data)
            else:
                from io import BytesIO

                Image.open(BytesIO(data)).verify()
            path.write_bytes(data)
        records[key] = dict(url=url, sha256=sha256(path.read_bytes()).hexdigest())
    return records


# Plot frame (x0, x1, y_top, y_bottom, ymin, ymax) measured in pixels at
# 1000x750 for the four LTspice and three CLIO graphs, native size for WinISD.
FRAMES = {
    "fig0.jpg": (74.5, 961.5, 52.5, 644, 0, 15),
    "fig1.jpg": (24.5, 988, 19.5, 717, 0, 15),
    "fig2.jpg": (74.5, 961.5, 52.5, 644, 50, 100),
    "fig3.jpg": (75, 975.5, 21.5, 714, 50, 100),
    "fig4.jpg": (74.5, 961.5, 52.5, 644, 60, 110),
    "fig5.jpg": (75, 975.5, 21.5, 714, 60, 110),
    "fig6.jpg": (25.5, 988, 19.5, 717, 0, 2.4),
    "SPL.png": (41, 1262.5, 69, 823, 0, 100),
    "excursion.png": (36, 1257.5, 64, 818, 0, 2.5),
    "excursionPR.png": (43, 1264.5, 66, 820, 0, 2.5),
}


def digitize(folder, key, *, blue=False):
    """Return log-frequency pixel centres and ordinate. Omit unobserved columns."""
    x0, x1, yt, yb, lo, hi = FRAMES[key]
    win = key.endswith(".png")
    with Image.open(folder / key) as img:
        img = img.convert("RGB")
        if not win:
            if abs(img.width / img.height - 4 / 3) > 0.005:
                raise ValueError(f"{key} aspect ratio has changed")
            img = img.resize((1000, 750), Image.Resampling.LANCZOS)
        elif (
            img.size
            != {
                "SPL.png": (1279, 849),
                "excursion.png": (1273, 851),
                "excursionPR.png": (1277, 853),
            }[key]
        ):
            raise ValueError(f"{key} dimensions have changed")
        rgb = np.asarray(img, dtype=float)
    start, stop = int(x0) + 4, int(x1) - 3
    top = int(yt) + 4
    rgb = rgb[top : int(yb) - 3, start:stop]
    r, g, b = rgb.transpose(2, 0, 1)
    if win:
        weights = (b - np.maximum(r, g) if blue else r - np.maximum(b, g)) - 55
    elif key in ("fig3.jpg", "fig5.jpg"):
        weights = g - (r + b) / 2 - 15
    else:
        grey = (r + g + b) / 3
        # Reject straight axes and gridlines using the column/row background.
        weights = np.minimum(np.median(grey, axis=0), np.median(grey, axis=1)[:, None]) - grey - 64
    weights = np.maximum(weights, 0)
    total = weights.sum(axis=0)
    good = total > 15
    # Weighted median resists isolated speckles and short tick marks.
    y = np.argmax(weights.cumsum(axis=0)[:, good] >= total[good] / 2, axis=0) + top
    x = np.arange(start, stop)[good]
    hz = 10.0 ** ((x - x0) / (x1 - x0) * (3 if win else 2) + (0 if win else 1))
    value = lo + (yb - y) * (hi - lo) / (yb - yt)
    return hz, value
