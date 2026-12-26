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
