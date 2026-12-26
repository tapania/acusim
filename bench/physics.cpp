#include "acusim/physics.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <iostream>

using namespace acusim;
using namespace acusim::physics;
using std::numbers::pi;

namespace {
constexpr int grid = 1024;
constexpr int passes = 128;
using Axis = std::array<double,grid>;
double consumed = 0;

// Taylor recurrence for J1 and Struve H1 valid on this benchmark domain.
// Recurrence ratios are compile-time constants in the unrolled version.
Complex series(double x) {
    double r = x*x/2, h = 8*x/(3*pi), R = r, H = h;
    for (int n=1; n<=24; ++n) {
        r *= -x*x/((n+1.)*(n+2.));
        h *= -x*x/((n+.5)*(n+1.5));
        R += r;
        H += h;
    }
    return {R,H};
}

template<class Fn>
double median_ns(const Axis& values, Fn fn) {
    std::array<double,7> runs{};
    for (double& elapsed : runs) {
        double checksum=0;
        auto start=std::chrono::steady_clock::now();
        for (int i=0; i<passes; ++i) {
            for (double t : values) {
                auto p=fn(t);
                checksum += p.real() + .5*p.imag();
            }
        }
        auto end=std::chrono::steady_clock::now();
        consumed += checksum;
        elapsed=std::chrono::duration<double,std::nano>(end-start).count()/(passes*grid);
    }
    std::sort(runs.begin(),runs.end());
    return runs[3];
}
}

int main() {
    Axis x{};
    double err=0;
    for (int i=0; i<grid; ++i) {
        x[i]=4.*(i+1)/grid;
        err=std::max(err,std::abs(detail::piston(x[i])-series(x[i])));
    }
    const double t0=median_ns(x,series), t1=median_ns(x,detail::piston);
    std::cout << "Piston 0 < ka <= 4, Taylor " << t0 << " ns, polynomial " << t1
              << " ns, speedup " << t0/t1 << "x, worst disagreement " << err << '\n';

    // Staircase with cached mid-segment impedances, shared trigonometry.
    // Approximate baseline compared on the same axial length and area profile.
    constexpr Duct horn{0,1,.4,.004,.036,0,Shape::conical};
    constexpr Air air;
    constexpr int n=16;
    constexpr double load=air.rho*air.c/horn.end_area;
    std::array<double,n> z{};
    for (int i=0; i<n; ++i) {
        double t=(i+.5)/n;
        double q=(1.-t)*std::sqrt(horn.area)+t*std::sqrt(horn.end_area);
        z[i]=air.rho*air.c/(q*q);
    }
    auto staircase=[&](double f) {
        Complex p=1, u=1./load;
        const double a = 2*pi*f*horn.length/(air.c*n);
        const double c = std::cos(a);
        const Complex s{0, std::sin(a)};
        for (int i=n-1; i>=0; --i) {
            auto pin = c*p + s*z[i]*u;
            u = s/z[i]*p + c*u;
            p = pin;
        }
        return p/u;
    };
    auto exact=[&](double f) {
        auto m=transfer(horn,f,air);
        return (m.A*load+m.B)/(m.C*load+m.D);
    };
    double rel=0;
    for (double& value : x) {
        value = 20 + value*195;
        rel=std::max(rel, std::abs(staircase(value)/exact(value)-1.));
    }
    const double t2=median_ns(x,staircase), t3=median_ns(x,exact);
    std::cout << "Cone ~20 to 800 Hz, 16 cylinders " << t2 << " ns, Webster " << t3
              << " ns, speedup " << t2/t3 << "x, worst relative disagreement " << rel << '\n'
              << "Checksum " << consumed << '\n';
    return !(std::isfinite(consumed) && err<1e-12 && rel<.05);
}
