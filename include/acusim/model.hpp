#pragma once
#include <complex>
#include <array>
#include <vector>
namespace acusim {
using Complex = std::complex<double>;
// SI units throughout, exp(+jwt), RMS. Node indices are zero-based.
struct Air { double rho=1.204, c=343.; };
struct Node { double volume=0, leakage=0; }; // m3, shunt conductance m3/(s Pa)
enum class Shape { cylinder, conical, exponential };
struct Duct {
    int from=0, to=1;
    double length=0.1, area=0.01, end_area=0.01, loss=0; // Np/m
    Shape shape=Shape::cylinder;
    double gap=0; // full slit height in m, area is total open area
    double sheet=0; // upstream specific flow resistance in Pa s/m, per open area
    std::vector<std::array<double,2>> loss_curve{}; // Hz, additional Np/m
};
enum class Filter { none, lowpass2, highpass2, lowpass4, highpass4 };
struct Drive {
    double volts=2.83, delay=0, cutoff=0; // signed RMS, seconds, Hz
    Filter filter=Filter::none;
    double fs=0;
    std::vector<std::array<double,6>> sos{}; // b0,b1,b2,1,a1,a2
};
struct Driver {
    int front=0, back=1; // positive velocity injects into front
    double area=0.008, mass=0.012, compliance=0.0008, damping=1.1; // dry mass
    double re=5.8, le=0.0004, bl=6.5; // bl=0 for passive radiator
    Drive drive{};
    double l2=0, r2=0; // optional additional shunted inductance (H, ohm)
    double ke=0; // optional semi-inductance in parallel with l2 and r2 (ohm sqrt(s))
    double creep_beta=0, creep_hz=0; // log compliance strength and corner
};
struct Outlet {
    int node=0;
    double area=0.008, x=0, y=0, z=0; // +z baffle normal
};
struct Model {
    Air air{};
    std::vector<Node> nodes;
    std::vector<Duct> ducts;
    std::vector<Driver> drivers;
    std::vector<Outlet> outlets;
};
struct Sample {
    std::vector<Complex> pressure, velocity, current, flow, duct_in, duct_out;
    // per node, driver, driver, outlet, duct, duct. flow positive radiating.
};
}
