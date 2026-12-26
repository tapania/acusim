"""Generate built-in examples for the CLI and the Python extension."""
from pathlib import Path
import json
import sys

dest = Path(sys.argv[1])
dest.parent.mkdir(exist_ok=True, parents=True)
rows = []
for path in sorted(Path('examples').glob('*.json')):
    payload = json.dumps(json.loads(path.read_text()), separators=(',', ':'))
    rows.append('{"%s",%s},' % (path.stem, json.dumps(payload)))
dest.write_text('\n'.join(rows)+'\n')

jobs = {name: json.loads(Path("studies/workflows", name+".json").read_text())
        for name in ("room", "field", "impulse", "tolerance", "box")}
jobs["crossover"] = json.loads(Path("studies/crossover/two_way.json").read_text())
jobs["parts"] = {**jobs["crossover"], "vary": {"parts.L1.l_mH": [1.2, 1.5, 1.8],
                                             "parts.C1.c_uF": [18, 22, 27],
                                             "parts.R1.r_ohm": [1.2, 1.5, 1.8]}}
jobs["polar"] = {"design": json.loads(Path("examples/two_way.json").read_text()),
                 "step_deg": 5, "sphere_order": 12}
jobs["analyze"] = {"design": jobs["tolerance"]["design"], "reference_db": 85}
lines = []
for name, data in sorted(jobs.items()):
    payload = json.dumps(data, separators=(",", ":"))
    lines.append('{"%s",%s},' % (name, json.dumps(payload)))
dest.with_name("jobs.inc").write_text("\n".join(lines)+"\n")
