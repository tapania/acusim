"""Small, dependency-free builders for ordinary Acusim design dictionaries."""

import math
import re

__all__ = ["ts_driver", "piston_mass_g", "add_line", "cabinet_mesh", "add_cabinet", "probe_plane",
           "horn_profile", "horn3d_profile"]


def _check(ok, message):
    if not ok:
        raise ValueError(message)


def _number(x, lo=1e-12, hi=1e9):
    _check(type(x) in (float, int) and lo <= x <= hi, f"expected number in [{lo}, {hi}], got {x!r}")
    return x


def _name(s):
    _check(isinstance(s, str) and re.fullmatch(r"[A-Za-z0-9_-]+", s), f"invalid ID {s!r}")
    return s


def piston_mass_g(sd_cm2, *, rho=1.204):
    """Low-ka air mass of ONE face of a baffled circular piston, in grams."""
    radius_m = math.sqrt(_number(sd_cm2) * 1e-4 / math.pi)
    return 1000 * (8 / 3) * _number(rho) * radius_m**3


def ts_driver(front, back, *, fs_hz, qes, qms, vas_l, re_ohm, sd_cm2,
              air_mass_g, le_mH=0, rho=1.204, c=343, volts=2.83):
    """Convert T/S parameters, explicitly removing air mass from inferred Mms."""
    _check(_name(front) != _name(back), "driver nodes must be distinct")
    for x in (fs_hz, qes, qms, vas_l, re_ohm, sd_cm2, rho, c):
        _number(x)
    w = math.tau * fs_hz
    cms = vas_l * 1e-3 / (rho * c**2 * (sd_cm2 * 1e-4)**2)
    mms = 1 / (w*w*cms)
    mmd_g = 1000*mms - _number(air_mass_g, 0)
    _check(mmd_g > 0, "air_mass_g must be smaller than inferred Mms")
    return dict(front=front, back=back, sd_cm2=sd_cm2, mmd_g=_number(mmd_g),
                cms_mm_N=_number(cms*1000), rms_Ns_m=_number(w*mms/qms),
                bl_Tm=_number(math.sqrt(w*mms*re_ohm/qes)), re_ohm=re_ohm,
                le_mH=_number(le_mH, 0), volts=_number(volts, -10000, 10000))


def add_line(project, name, start, end, path_mm, areas_cm2, *,
             shape="conical", loss_Np_m=0):
    """Add 1D segments along a 3D polyline and return ordered node names for taps.

    Coordinates determine path lengths only. Bends and packaging are not solved.
    Existing endpoint volumes are retained, absent endpoints created at zero.
    """
    _name(name)
    _check(_name(start) != _name(end), "line endpoints must be distinct")
    _check(shape in ("conical", "exponential", "cylinder"), "invalid line shape")
    _number(loss_Np_m, 0)
    n = len(path_mm)
    _check(2 <= n <= 64 and len(areas_cm2) == n, "give one area per point, 2..64 points")
    for point in path_mm:
        _check(len(point) == 3, "use xyz triples in mm")
        for value in point:
            _number(value, -1e9)
    for area in areas_cm2:
        _number(area)
    nodes = project.get("nodes", {}).copy()
    ducts = project.get("ducts", {}).copy()
    ids = [start] + [f"{name}_n{i}" for i in range(1, n-1)] + [end]
    _check(len(set(ids)) == n and not nodes.keys() & set(ids[1:-1]), "line node name collision")
    for key in ids:
        nodes.setdefault(key, 0)
    for i in range(n-1):
        key = f"{name}_{i}"
        _check(key not in ducts, f"duct {key} already exists")
        a, b = areas_cm2[i:i+2]
        length = _number(math.dist(path_mm[i], path_mm[i+1]))
        duct = {"from": ids[i], "to": ids[i+1], "length_mm": length,
                "area_cm2": a, "shape": "cylinder", "loss_Np_m": loss_Np_m}
        if a != b:
            _check(shape != "cylinder", "cylinder requires equal areas")
            duct.update(shape=shape, end_cm2=b)
        ducts[key] = duct
    _check(len(nodes) <= 64 and len(ducts) <= 254, "line would exceed project size")
    project.update(nodes=nodes, ducts=ducts)
    return ids


def _cabinet(size_mm, cells, patches):
    _check(len(size_mm) == 3 and len(cells) == 3, "size_mm and cells must be xyz triples")
    for width in size_mm:
        _number(width)
    _check(all(type(n) is int and n >= 1 for n in cells), "positive integer cell counts required")
    x, y, z = cells
    _check(4*(x*y + x*z + y*z) <= 2048, "cabinet exceeds 2048 triangles")
    _check(1 <= len(patches) <= 64, "provide 1..64 named patches")
    labels, outlets = {}, {}
    for number, (name, spec) in enumerate(patches.items()):
        _name(name)
        face, u, v, w, h = spec
        _check(face in ("+x", "-x", "+y", "-y", "+z", "-z"), "invalid face")
        axis = "xyz".index(face[1])
        a, b = (axis+1) % 3, (axis+2) % 3
        _check(all(type(n) is int for n in (u, v, w, h)), "use integer patch cells")
        _check(0 <= u < u+w <= cells[a] and 0 <= v < v+h <= cells[b],
               f"patch {name} extends outside face or has no area")
        for i in range(u, u+w):
            for j in range(v, v+h):
                _check((face, i, j) not in labels, f"overlapping patch {name}")
                labels[face, i, j] = number
        area = w*h * size_mm[a]*size_mm[b] / (100*cells[a]*cells[b])
        outlets[name] = {"area_cm2": _number(area)}

    vertices, triangles, indices = [], [], {}

    def vertex(axis, side, i, j):
        # Deduplicate by integer lattice coordinates, including edges and corners.
        xyz = [0, 0, 0]
        xyz[axis] = side*cells[axis]
        xyz[(axis+1) % 3], xyz[(axis+2) % 3] = i, j
        key = tuple(xyz)
        if key not in indices:
            indices[key] = len(vertices)
            vertices.append([size_mm[d]*(xyz[d]/cells[d] - .5) for d in range(3)])
        return indices[key]

    for axis, letter in enumerate("xyz"):
        for side, sign in enumerate("-+"):
            for i in range(cells[(axis+1) % 3]):
                for j in range(cells[(axis+2) % 3]):
                    source = labels.get((sign+letter, i, j), -1)
                    a = vertex(axis, side, i, j)
                    b = vertex(axis, side, i+1, j)
                    c = vertex(axis, side, i+1, j+1)
                    d = vertex(axis, side, i, j+1)
                    if not side:
                        b, d = d, b
                    triangles.extend(([a, b, c, source], [a, c, d, source]))
    return dict(vertices_mm=vertices, triangles=triangles, sources=list(patches)), outlets


def cabinet_mesh(size_mm, cells, patches):
    """Return a custom BEM mesh. Patches map node ID to (face,u,v,width,height)."""
    return _cabinet(size_mm, cells, patches)[0]


def add_cabinet(project, size_mm, cells, patches):
    """Set BEM and matching outlets on a project with existing radiator nodes."""
    _check("bem" not in project and not project.get("outlets"), "cabinet requires unused bem and outlets")
    _check(set(patches) <= set(project["nodes"]), "each patch must name a project node")
    mesh, outlets = _cabinet(size_mm, cells, patches)
    project.update(bem=mesh, outlets=outlets)


def probe_plane(origin_mm, u_mm, v_mm, shape=(13, 9)):
    """Generate an affine microphone grid in mm. u varies fastest, edges included."""
    _check(len(shape) == 2 and all(type(n) is int and n >= 2 for n in shape),
           "shape needs two integer counts of at least two")
    nx, ny = shape
    _check(nx*ny <= 720, "grid exceeds 720 probes")
    for p in (origin_mm, u_mm, v_mm):
        _check(len(p) == 3, "use xyz triples in mm")
        for value in p:
            _number(value, -1e9)
    _check(any(u_mm[i]*v_mm[j] != u_mm[j]*v_mm[i] for i, j in ((0, 1), (0, 2), (1, 2))),
           "grid needs two independent edge vectors")
    return [[_number(o + x*u/(nx-1) + y*v/(ny-1), -1e9)
             for o, u, v in zip(origin_mm, u_mm, v_mm)]
            for y in range(ny) for x in range(nx)]


def horn_profile(kind, throat_radius_mm, mouth_radius_mm, length_mm=None, *,
                 segments=48, modes=None, elements=None):
    """Build the horn object. Tractrix uses its natural length unless stretched."""
    a = _number(throat_radius_mm, .01, 1e5)
    b = _number(mouth_radius_mm, a, 1e5)
    _check(kind in ("conical", "exponential", "tractrix", "oblate_spheroid"),
           "unknown horn profile")
    _check(type(segments) is int and 1 <= segments <= 512, "expected 1..512 segments")
    if kind == "tractrix":
        _check(b > a, "tractrix requires a flare")
        u0 = math.acosh(b/a)
        zoom = u0 - math.tanh(u0)
        if length_mm is None:
            length_mm = b * zoom
    length = _number(length_mm, 1e-6, 1e5)
    wall = [[0, a]]
    if kind != "conical":
        for i in range(1, segments):
            t = i/segments
            if kind == "tractrix":
                u = (1-t)*u0
                z, r = length*(1-(u-math.tanh(u))/zoom), b/math.cosh(u)
            elif kind == "oblate_spheroid":
                z, r = length*t, math.sqrt(a*a+(b*b-a*a)*t*t)
            else:
                z, r = length*t, a*(b/a)**t
            wall.append([z, r])
    wall.append([length, b])
    _check(all(q[0]-p[0] >= 1e-6 for p, q in zip(wall, wall[1:])),
           "stations too close, use fewer segments")
    h = dict(wall_mm=wall)
    for name, value, limit in (("modes", modes, 28), ("elements", elements, 512)):
        if value is not None:
            _check(type(value) is int and 1 <= value <= limit, f"invalid {name}")
            h[name] = value
    return h


def horn3d_profile(kind, throat_mm, mouth_mm, length_mm, *, segments=12, cells=8,
                   exponent=2, offset_mm=(0, 0), shell_mm=0):
    """Loft from a round inlet to a superellipse. All sizes are full dimensions in mm."""
    a = _number(throat_mm)
    length = _number(length_mm)
    _check(len(mouth_mm) == len(offset_mm) == 2, "expected width, height and x, y offsets")
    b, c = (_number(x) for x in mouth_mm)
    dx, dy = (_number(x, -1e5, 1e5) for x in offset_mm)
    _check(kind in ("conical", "exponential", "oblate_spheroid"), "unknown 3D horn profile")
    _check(type(segments) is int and 1 <= segments <= 256, "invalid number of segments")
    _check(type(cells) is int and 2 <= cells <= 48 and cells % 2 == 0, "cells must be even")
    _number(exponent, 1, 64)
    _number(shell_mm, 0, 1e5)

    def dimension(t, end):
        if kind == "exponential":
            return a * (end / a)**t
        if kind == "oblate_spheroid":
            return math.sqrt(a*a + (end*end - a*a)*t*t)
        return a + (end-a)*t

    rows = []
    for i in range(segments+1):
        t = i/segments
        rows.append([t*length, dimension(t, b), dimension(t, c), 2+t*(exponent-2),
                     (1-t)*dx, (1-t)*dy])
    return dict(sections_mm=rows, cells=cells, shell_mm=shell_mm)
