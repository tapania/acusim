#include "acusim/pistons.hpp"
#include "acusim/physics.hpp"
#include "quadrature.hpp"

namespace acusim::pistons {
namespace {
using std::numbers::pi;
double radius(const Outlet& o) {return std::sqrt(o.area/pi);}
double spacing(const Outlet& a,const Outlet& b) {return std::hypot(a.x-b.x,a.y-b.y);}

// Integrate f(r) r dr dtheta over a displaced disk. At radius r the
// disk subtends 2 alpha. Parametrize r=d-a cos(t) to smooth tangencies.
// The callback includes r so the inner Rayleigh 1/r cancels exactly.
template<class F> Complex rings(double d,double a,const quadrature::Rule& rule,F f) {
    Complex sum{};
    for(size_t i=0;i<rule.x.size();++i) {
        double t=pi*rule.x[i], h=a*std::sin(t), r=d-a*std::cos(t);
        double y=h*std::sqrt((d+r+a)*(d+r-a));
        double alpha=std::atan2(y,r*r+(d-a)*(d+a));
        sum+=(rule.w[i]*h*alpha)*f(r);
    }
    return (2*pi)*sum;
}

// Double area average of ik rho c exp(-ikR)/(2 pi R). No far-field
// approximation. Fix the integration order for exact reciprocity.
Complex mutual(double a,double b,double d,double k,Air air) {
    if(a>b) std::swap(a,b);
    quadrature::Rule inner(24+int(std::ceil(1.5*k*a)));
    quadrature::Rule outer(24+int(std::ceil(1.5*k*b)));
    Complex integral=rings(d,b,outer,[&](double x) {
        return x*rings(x,a,inner,[&](double r) {
            return physics::detail::phase(-k*r);
        });
    });
    return Complex(0,air.rho*air.c*k/(2*pi))/(pi*a*a*pi*b*b)*integral;
}
} // namespace

void validate(const std::vector<Outlet>& outlets,double hz,Air air) {
    if(outlets.size()<2 || outlets.size()>64 || !(hz>0 && air.rho>0 && air.c>0 &&
            std::isfinite(hz+air.rho+air.c)))
        throw std::invalid_argument("mutual loading needs 2..64 pistons, positive frequency and medium");
    for(size_t i=0;i<outlets.size();++i) {
        const auto& a=outlets[i];
        if(!(a.area>0 && std::isfinite(a.x+a.y+a.z+a.area) && a.z==outlets[0].z))
            throw std::invalid_argument("mutual loading needs coplanar disks with positive areas");
        if(!(2*pi*hz*radius(a)/air.c<=80))
            throw std::invalid_argument("mutual loading requires piston ka <= 80");
        for(size_t j=0;j<i;++j) {
            auto& b=outlets[j];
            if(spacing(a,b)<(radius(a)+radius(b))*(1-1.e-14))
                throw std::invalid_argument("mutual loading requires non-overlapping outlets, check xyz_mm");
        }
    }
}

std::vector<Complex> loading(const std::vector<Outlet>& outlets,double hz,Air air) {
    validate(outlets,hz,air);
    const size_t n=outlets.size();
    std::vector<Complex> z(n*n);
    for(size_t i=0;i<n;++i) {
        auto& a=outlets[i];
        z[i*n+i]=physics::radiation(a.area,hz,air);
        for(size_t j=0;j<i;++j) {
            auto& b=outlets[j];
            z[i*n+j]=z[j*n+i]=mutual(radius(a),radius(b),spacing(a,b),2*pi*hz/air.c,air);
        }
    }
    return z;
}
}
