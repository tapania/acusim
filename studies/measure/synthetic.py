"""Generate analytical ZMA fixtures for the measurement tutorial. No physical data."""
import argparse
import cmath
import math
from pathlib import Path

from acusim.measure import write_trace


def sweep(*, mass_g=0., box_l=None, lr2=False):
    # Synthetic moving-coil motor, SI units, air-loaded Mms=18 g.
    hz = [10*200**(i/240) for i in range(241)]
    z = []
    for f in hz:
        s = 2j*math.pi*f
        stiffness = 1/.00075
        if box_l is not None:
            stiffness += 1.204*343**2*.012**2/(box_l*.001)
        mech = 1.3 + s*(.018+mass_g*.001) + stiffness/s
        coil = 5.8 + s*.00032
        if lr2:
            coil += 1/(1/3.2 + 1/(s*.0014))
        z.append(coil + 6.6**2/mech)
    return dict(kind="zma", hz=hz, ohm=list(map(abs, z)),
                phase_deg=[math.degrees(cmath.phase(a)) for a in z])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--lr2", action="store_true")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    for name, options in [("free", {}), ("mass", dict(mass_g=9)), ("box", dict(box_l=12))]:
        write_trace(args.output/(name+".zma"), sweep(**options, lr2=args.lr2))
