#pragma once
#include "acusim/model.hpp"
#include <array>
#include <vector>

// Rigid axisymmetric waveguide, mouth flush in an infinite plane.
// SI units. RMS, exp(+i omega t). Positive velocity points toward the mouth.
namespace acusim::horn {
struct Station { double z, radius; };
struct Profile {
    std::vector<Station> wall;
    int modes=10;       // radial basis size including the plane mode
    int elements=48;    // minimum number of quadratic elements in z
};
struct Geometry {
    double throat_area, mouth_area, volume, max_step;
    int elements;
};
struct Response {
    Complex impedance;          // mean throat pressure / input volume flow
    Complex normalized;         // impedance * throat area / (rho c)
    std::vector<Complex> field; // observed pressure per input volume flow
    std::vector<Complex> mouth; // radial velocity coefficients / mean throat velocity
    double power_error;         // absolute error in normalized real input impedance
};
Geometry inspect(const Profile&);
// Matrix of mean projected mouth pressure / (rho c) per velocity coefficient.
std::vector<Complex> radiation(double ka, int modes);
Response solve(const Profile&, double hz, const std::vector<double>& direction_cosines,
               double distance=1, Air air={});
// Rayleigh integral. Coordinates in metres relative to mouth centre.
// Points must be in the forward half-space, at least 1.5 mouth radii away.
Response solve_points(const Profile&, double hz, const std::vector<std::array<double,3>>&,
                      Air air={});
}
