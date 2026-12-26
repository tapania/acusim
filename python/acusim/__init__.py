"""Acusim C++ bindings. Inputs and outputs are ordinary JSON-compatible dicts."""
import json
from . import _native

__version__ = "0.2.0"


def _run(command, design, summary=False):
    data = json.dumps(design, allow_nan=False, separators=(",", ":"))
    return json.loads(_native.run(command, data, summary))


def schema():
    """Get the structural input schema. Use validate for cross-field checks."""
    return json.loads(_native.run("schema", ""))


def examples():
    """Map available template names to descriptions."""
    return json.loads(_native.run("list", ""))


def example(name="sealed"):
    """Return a fresh editable design."""
    return json.loads(_native.run("example", name))


def horn_mesh(design):
    """Expand a horn3d design into a reusable tagged triangle surface."""
    return _run("horn-mesh", design)


def validate(design):
    """Check inputs, topology and mesh without a frequency sweep."""
    return _run("validate", design)


def simulate(design, *, summary=False, reference=False):
    """Run a frequency sweep. Use reference=True for augmented equations."""
    return _run("reference" if reference else "simulate", design, summary)


def diagnose(design):
    """Report worst response, travel, voltage, current and duct speeds with Hz."""
    return _run("diagnose", design)


def optimize(design):
    """Search goal.vary and return the design plus feasibility and replay metrics."""
    return _run("optimize", design)


def crossover(job):
    """Solve a passive crossover against the coupled driver and acoustic network."""
    return _run("crossover", job)


def polar(design, **options):
    """Collect polars, beamwidth, power and listening curves on a shared grid."""
    if options:
        return _run("polar", dict(design=design, **options))
    return _run("polar", design)


def analyze(design, **options):
    """Report bandwidth, phase, group delay, impedance and linear drive limits."""
    if options:
        return _run("analyze", dict(design=design, **options))
    return _run("analyze", design)


def tolerance(design, ranges=None, *, samples=128, seed=0):
    """Sweep independent manufacturing ranges and rank endpoint effects."""
    if ranges is None:
        if seed != 0 or samples != 128:
            raise ValueError("supply ranges or a complete tolerance job")
        return _run("tolerance", design)
    return _run("tolerance", dict(design=design, ranges=ranges, samples=samples, seed=seed))


def room(design, **options):
    """Calculate direct and reflected pressures, modal frequencies and Sabine time."""
    return _run("room", dict(design=design, **options) if options else design)


def impulse(design, **options):
    """Generate a periodic band-limited impulse and step at positive DFT bins."""
    if options or "design" not in design:
        return _run("impulse", dict(design=design, **options))
    return _run("impulse", design)


def catalog():
    """Discover CLI pipelines, Python modules and example jobs."""
    return json.loads(_native.run("catalog", ""))


def job(name):
    """Get a fresh editable input for a workflow in catalog()["jobs"]."""
    return json.loads(_native.run("job", name))
