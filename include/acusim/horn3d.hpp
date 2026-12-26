#pragma once
#include "acusim/bem.hpp"
#include "acusim/model.hpp"

// SI, RMS, exp(+i omega t). Closed triangular boundary, one uniform piston.
// The air volume has rigid walls (-1), inlet (0), aperture (1). For a
// freestanding horn the outer shell (2) and the shared aperture enclose
// the exterior obstacle. An unsplit free-space mesh uses only -1 and 0
// and encloses the solid instead. Wind each closed surface outward.
namespace acusim::horn3d {
using bem::Vec3;
struct Geometry {
    bem::Mesh mesh;
    bool baffled=true;
    double air_volume=0;  // m^3 for a custom free-space geometry
    bool symmetry=true;  // use only verified reflection permutations
};
struct Section {
    double z,width,height; // axial station from inlet and full dimensions
    double exponent=2;     // ellipse = 2, rectangle = 0
    double x=0,y=0;        // transverse offset
};
struct Info {
    double throat_area=0, mouth_area=0, volume=0, max_edge=0;
    int faces=0, unknowns=0, reflections=0;
};
struct Response {
    double aperture_power_error=0;    // absolute error in real normalized impedance
    Complex impedance;               // Pa per m^3/s
    std::vector<Complex> field;       // Pa per m^3/s
    std::vector<Complex> pressure;    // p/(rho c) per unit throat speed, face order
    std::vector<Complex> velocity;    // outward mouth / inlet velocity, aperture order
};
// End plane at z=0. Zero shell thickness selects infinite baffle.
Geometry loft(const std::vector<Section>&, int cells, double shell=0);
Info inspect(const Geometry&);
void validate_points(const Geometry&, const std::vector<Vec3>&);
Response solve(const Geometry&,double hz,const std::vector<Vec3>& directions,
               double distance=1,Air air={});
Response solve_points(const Geometry&,double hz,const std::vector<Vec3>& points,Air air={});
}
