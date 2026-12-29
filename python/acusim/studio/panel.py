"""Rectangular Kirchhoff plate FEM, one-way Rayleigh radiation into a baffle."""
from functools import lru_cache

import numpy as np
from scipy.linalg import eigh


@lru_cache(maxsize=32)
def _beam(length, n):
    # Cubic Hermite basis [w0, w'0, w1, w'1]. Four-point quadrature
    # integrates all products through degree seven exactly.
    x, w = np.polynomial.legendre.leggauss(4)
    t, h = (x+1)/2, length/n
    b = np.array([[1, 0, -3, 2], [0, h, -2*h, h],
                  [0, 0, 3, -2], [0, 0, -h, h]])
    basis = []
    for order in range(3):
        q = np.zeros((4*n, 2*n+2))
        shape = np.vander(t, b.shape[1], increasing=True) @ b.T / h**order
        for i in range(n):
            q[4*i:4*i+4, 2*i:2*i+4] = shape
        basis.append(q)
        b = b[:, 1:] * np.arange(1, b.shape[1])
    weight = np.tile(w*h/2, n)
    position = (np.arange(n)[:, None]+t).ravel()*h - length/2
    return [q.T @ (weight[:, None]*q) for q in basis], basis[0], position, weight


def laminate(layers):
    """Perfectly bonded isotropic layers (mm, GPa, kg/m³), common Poisson 0.3."""
    t, e, rho = np.array(layers, float).T
    if not np.isfinite(layers).all() or min(t.min(), e.min(), rho.min()) <= 0:
        raise ValueError("invalid plate materials")
    t *= .001
    e *= 1e9
    z = np.cumsum(t)-t/2
    neutral = np.average(z, weights=e*t)
    return (e*t @ (t*t/12 + (z-neutral)**2))/(1-.3**2), t @ rho


def plate(width_mm, height_mm, layers, loss, hz, pressure_pa=1, *,
          cells=(5, 6), modes=32, probe_m=(0, 0, 1)):
    """Simply supported edges, spatially uniform RMS excitation per frequency."""
    f = np.atleast_1d(np.asarray(hz, float))
    if (min(width_mm, height_mm, loss, probe_m[2], modes, f.min()) <= 0
            or not np.isfinite(f).all() or any(not 2 <= n <= 14 for n in cells)):
        raise ValueError("invalid plate, loss, frequency, probe or mesh")
    rigidity, mass = laminate(layers)
    nx, ny = cells
    (mx, gx, kx), bx, x, wx = _beam(width_mm/1000, nx)
    (my, gy, ky), by, y, wy = _beam(height_mm/1000, ny)
    # w=0 and tangential derivative=0 on each edge. Normal slope is free.
    ix, iy = np.indices((len(mx), len(my)))
    keep = np.flatnonzero((ix != 0) & (ix != 2*nx) & (iy != 0) & (iy != 2*ny))
    sub = np.ix_(keep, keep)
    k = (np.kron(kx, my) + 2*np.kron(gx, gy) + np.kron(mx, ky))[sub]
    m = np.kron(mx, my)[sub]
    lam, phi = eigh(rigidity*k, mass*m, subset_by_index=[0, min(modes, len(keep))-1])
    shapes = np.kron(bx, by)[:, keep] @ phi
    area = np.kron(wx, wy)
    omega = 2*np.pi*f
    force = np.broadcast_to(pressure_pa, f.shape)[:, None] * (area @ shapes)
    q = force / (lam[None, :]*(1+1j*loss) - omega[:, None]**2)
    velocity = (1j*omega[:, None]*q) @ shapes.T
    px, py, pz = probe_m
    r = np.sqrt((x[:, None]-px)**2+(y-py)**2+pz*pz).ravel()
    green = np.exp(-1j*omega[:, None]*r/343)/r
    pressure = 1.204j*omega/(2*np.pi) * ((green*velocity) @ area)
    return dict(modes_hz=np.sqrt(lam)/(2*np.pi), pressure_pa=pressure,
                mass_kg=mass*area.sum(), velocity_rms=np.sqrt(abs(velocity)**2 @ area/area.sum()))
