#pragma once
#include "model.hpp"

namespace acusim::pistons {
// Coplanar, non-overlapping circular pistons in a rigid infinite baffle.
// Return the reciprocal row-major acoustic impedance, Pa per m^3/s,
// for Network::solve_loaded. Units are SI, with RMS and exp(+i omega t).
void validate(const std::vector<Outlet>&, double hz, Air air={});
std::vector<Complex> loading(const std::vector<Outlet>&, double hz, Air air={});
}
