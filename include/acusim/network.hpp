#pragma once
#include "acusim/model.hpp"
#include <memory>

namespace acusim {

// A compiled, owning copy of the circuit with reusable numeric workspace.
// Use one Network per thread. Reuse Sample to avoid output allocations.
class Network {
public:
    explicit Network(const Model&);
    ~Network();
    Network(Network&&) noexcept;
    Network& operator=(Network&&) noexcept;

    // Reuse the compiled plan. Endpoints and counts must remain unchanged.
    void retune(const Model&);

    // reference=true forces the augmented, pivoted solver.
    void solve(double f_hz, Sample& out, bool reference=false);

    // Replaces ALL piston loads with row-major Z in Pa/(m^3/s).
    // For outlet i, pressure_i = sum_j Z[i*n+j] * flow_j.
    void solve_loaded(double f_hz, Sample& out, const std::vector<Complex>& Z);

    // True when the last successful solve used the pivoted path.
    bool used_reference() const noexcept;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

} // namespace acusim
