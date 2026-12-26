"""Acusim C++ bindings. Inputs and outputs are ordinary JSON-compatible dicts."""
import json
from . import _native

__version__ = "0.1.0"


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
