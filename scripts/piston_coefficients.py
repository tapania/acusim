"""Regenerate the piston approximations in include/acusim/physics.hpp with mpmath."""

import mpmath as m

m.mp.dps = 55


def show(fn, n):
    coeff = m.chebyfit(fn, [-0.5, 0.5], n)
    print(", ".join(format(float(c), ".17g") for c in coeff))


def x(t):
    return 4 * m.sqrt(t + 0.5)


def z(t):
    return 8 / m.sqrt(t + 0.5)


def reduced(t):
    a = z(t)
    h = m.besselj(1, a) + 1j * m.bessely(1, a)
    return h * m.sqrt(m.pi * a / 2) * m.exp(-1j * (a - 3 * m.pi / 4))


show(lambda t: (1 - m.besselj(1, 2 * x(t)) / x(t)) / x(t) ** 2, 16)
show(lambda t: m.struveh(1, 2 * x(t)) / x(t) ** 2, 16)
show(lambda t: m.re(reduced(t)), 14)
show(lambda t: m.im(reduced(t)) / m.sqrt(t + 0.5), 14)
show(lambda t: m.struveh(1, z(t)) - m.bessely(1, z(t)), 19)
