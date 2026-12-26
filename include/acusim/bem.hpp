#pragma once

#include <array>
#include <complex>
#include <vector>

namespace acusim::bem {
using Vec3 = std::array<double,3>;
struct Face {
    std::array<int,3> vertices; // right hand rule, normal points out of solid
    int source = -1; // -1 rigid, 0..sources-1 independent unit outward normal velocities
};
struct Mesh {
    std::vector<Vec3> vertices; // m
    std::vector<Face> faces;
};
struct Basis {
    int sources = 0;
    std::vector<std::complex<double>> loading;  // [patch * sources + source], Pa/(m/s)
    std::vector<std::complex<double>> pressure; // [probe * sources + source], Pa/(m/s)
    std::vector<double> area;                   // per patch, m^2
    double max_edge = 0;                        // m, for resolution checks
};

// Validate connectivity and return sources, area and max_edge without solving.
Basis inspect(const Mesh&);

// Exterior Helmholtz, exp(+i omega t). Far-field probes normalized internally.
// Experimental direct integral formulation, see docs/bem.md for restrictions.
Basis solve(const Mesh&, double hz, const std::vector<Vec3>& directions,
            double distance_m = 1., double rho = 1.204, double c = 343.);

// Full finite-distance layer potentials. Points must be strictly exterior.
void validate_exterior(const Mesh&,const std::vector<Vec3>& points_m);
Basis solve_points(const Mesh&,double hz,const std::vector<Vec3>& points_m,
                   double rho=1.204,double c=343.);

// Centered box, outward +z front has one rectangular radiator, 2..13 subdivisions.
Mesh box(Vec3 size_m, int subdivisions = 4);
}
