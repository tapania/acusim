# Acoustic kernels

| Calculation | Code | Independent check |
|---|---|---|
| Cylindrical, conical and exponential ducts | [Webster transfer](../include/acusim/physics.hpp) | [Static, cutoff and transfer tests](../tests/physics.cpp) |
| Baffled piston impedance and field | [Disk integrals](../include/acusim/physics.hpp) | [Quadrature](../tests/physics.cpp) |
| Mutual loading | [Disk pair integral](../src/pistons.cpp) | [Power balance](../tests/test_radiation.py) |
| Coupled driver and chamber | [Network](../src/network.cpp) | [Balance and reference](../tests/network.cpp) |
| Round horn | [Modal FEM](../src/horn.cpp) | [Rayleigh and flux](../tests/horn.cpp) |
| 3D horn and exterior | [Shared pressure kernels](../src/reconstruction.hpp) | [Interface](../tests/horn3d.cpp), [sphere](../tests/bem.cpp) |

Regenerate the Bessel and Struve fits with [piston_coefficients.py](../scripts/piston_coefficients.py) and mpmath. Duct attenuation is in Np/m. The [Webster approximation](https://euphonics.org/4-2-3-the-webster-horn-equation/) assumes a plane cross-sectional pressure. Switch to a horn domain when transverse variation matters.
