#include "acusim/physics.hpp"
#include "acusim/pistons.hpp"
#include <algorithm>
#include <cstdlib>
#include <iostream>

using namespace acusim;
using namespace acusim::physics;
using std::numbers::pi;

namespace {
void check(bool pass, const char* message) {
    if (!pass) {
        std::cerr << "Physics test failed: " << message << "\n";
        std::exit(1);
    }
}

// Integral of the piston kernel over theta. Independent 8-point Gauss rule
// on each subinterval. Avoid subtracting nearly equal values as ka -> 0.
Complex quadrature(double ka) {
    constexpr double x[] = {0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363};
    constexpr double w[] = {0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763};
    const int n = 8 + int(2*ka);
    Complex integral{};
    for (int i=0; i<n; ++i) {
        for (int k=0; k<4; ++k) {
            for (double sign : {-1., 1.}) {
                double theta = (i + .5 + .5*sign*x[k]) * (pi/(2*n));
                double c = std::cos(theta), a = ka*std::sin(theta), s = std::sin(a);
                integral += (w[k]*c*c) * Complex{2*s*s, std::sin(2*a)};
            }
        }
    }
    return integral / double(n);
}

void piston_test() {
    double worst=0;
    for (int i=0; i<=1000; ++i) {
        double ka = i < 800 ? i/100. : 8.*std::exp((i-800)/60.);
        auto val = detail::piston(ka);
        worst = std::max(worst, std::abs(val-quadrature(ka)));
        check(val.real() >= 0, "passive radiation");
        check(std::abs(1.-detail::jinc(2*ka)-val.real()) < 2e-15, "far-field consistency");
    }
    check(worst < 2e-13, "radiation vs quadrature");
    constexpr double x=1e-10;
    auto low = detail::piston(x);
    check(std::abs(low.real()/(x*x) - .5)<1e-15, "low ka resistance");
    check(std::abs(low.imag()/x-8/(3*pi))<2e-15, "low ka reactance");
    Air air;
    double area = .02, f = 3000;
    auto ka = 2*pi*f/air.c * std::sqrt(area/pi);
    check(std::abs(radiation(area,f,air)*area/(air.rho*air.c)-quadrature(ka)) < 5e-14,
          "radiation dimensions");
    std::cout << "Piston vs quadrature (1001 points), worst absolute error " << worst << '\n';
}

Matrix product(Matrix l, Matrix r) {
    return {l.A*r.A+l.B*r.C, l.A*r.B+l.B*r.D, l.C*r.A+l.D*r.C, l.C*r.B+l.D*r.D};
}

// Independent midpoint stair-step approximation.
Matrix reference(const Duct& tube, double f, int n) {
    Air air;
    Complex u{tube.loss*tube.length/n, 2*pi*f*tube.length/(air.c*n)};
    auto c=std::cosh(u), s=std::sinh(u);
    Matrix result{1,0,0,1};
    for (int i=0; i<n; ++i) {
        const double t = (i+.5)/n;
        const double q = (1-t)*std::sqrt(tube.area) + t*std::sqrt(tube.end_area);
        const double area = tube.shape == Shape::conical ? q*q
                          : tube.area * std::pow(tube.end_area/tube.area, t);
        const double z = air.rho*air.c/area;
        result = product(result, {c, z*s, s/z, c});
    }
    return result;
}

void duct_test() {
    constexpr Air air;
    constexpr double len = .4;
    for (auto shape : {Shape::conical, Shape::exponential}) {
        for (double area : {.001, .01, .04}) {
            for (double loss : {0., .3}) {
                Duct d{0,1,len,.01,area,loss,shape};
                double f0 = std::abs(std::log(std::sqrt(area/d.area))) * air.c / (2*pi*len);
                for (double f : {0., 1e-8, .2, f0, 40., 100., 500., 1200.}) {
                    auto m = transfer(d,f,air);
                    check(std::abs(m.A*m.D-m.B*m.C-1.) < 2e-13, "two-port reciprocity");
                    auto reverse=d;
                    std::swap(reverse.area,reverse.end_area);
                    auto r = transfer(reverse,f,air);
                    check(std::abs(r.D-m.A) < 1e-13, "reverse transfer");
                    auto coarse = reference(d,f,1024), fine = reference(d,f,2048);
                    const double z = air.rho*air.c/std::sqrt(area*d.area);
                    auto agrees = [](Complex a, Complex b, Complex c) {
                        return std::abs(a-(4.*b-c)/3.) < 1e-9;
                    };
                    check(agrees(m.A, fine.A, coarse.A) && agrees(m.B/z, fine.B/z, coarse.B/z)
                       && agrees(m.C*z, fine.C*z, coarse.C*z) && agrees(m.D, fine.D, coarse.D),
                          "taper vs Richardson-extrapolated cylinder cascade");
                }
            }
        }
    }

    Duct d{0,1,len,.01,.01,0,Shape::cylinder};
    auto m = transfer(d,air.c/(2*len),air);
    check(std::abs(m.A+1.)<1e-14 && std::abs(m.B)<1e-10, "half-wave cylinder");
    d.loss=.3;
    auto lossy=transfer(d,100.,air);
    double z=air.rho*air.c/d.area;
    check(std::abs(std::abs(lossy.A+lossy.B/z)-std::exp(d.loss*d.length))<1e-14, "positive attenuation");
}

void piston_pair() {
    // Independent four-dimensional integration over two disks about
    // their own centres. Richardson extrapolate the radial midpoint rule.
    constexpr double a=.055,b=.024,d=.096;
    std::vector<Outlet> outlets{{0,pi*a*a},{1,pi*b*b,d}};
    Air air;
    for(double f:{30.,800.,3700.}) {
        auto z=pistons::loading(outlets,f,air);
        check(z[0]==radiation(outlets[0].area,f,air) && z[1]==z[2],"reciprocal piston load");
        auto integral=[&](int n) {
            Complex sum{};
            constexpr int nt=48;
            double k=2*pi*f/air.c;
            for(int i=0;i<n;++i) for(int j=0;j<n;++j)
                for(int u=0;u<nt;++u) for(int v=0;v<nt;++v) {
                    double ra=(i+.5)/n, rb=(j+.5)/n;
                    double x=2*pi*u/nt, y=2*pi*v/nt;
                    double r=std::hypot(d+b*rb*cos(y)-a*ra*cos(x),b*rb*sin(y)-a*ra*sin(x));
                    sum+=ra*rb*std::exp(Complex(0,-k*r))/r;
                }
            return sum*Complex(0,4*air.rho*f/(nt*nt*n*n));
        };
        auto ref=(16.*(4.*integral(32)-integral(16))-(4.*integral(16)-integral(8)))/45.;
        check(std::abs(z[1]/ref-1.)<2e-6,"mutual pressure and phase");
    }
    // A microphone over the rim at 0.1 mm. Reference evaluated at 35 digits
    // using the exact half-angle acos(sqrt(R^2-z^2)/(2a)) and wavenumber 1.
    Complex near=point_field({0,pi*.01},343/(2*pi),air,{.1,0,.0001});
    check(std::abs(near-Complex(65.56240117091564,832.4865470810424))<1e-6,"piston rim");
}

void field_and_filters() {
    constexpr Air a;
    Outlet o;
    auto p=far_field(o,a.c,a,0,0,2.);
    check(std::abs(p-Complex{0,a.rho*a.c/2}) < 1e-12, "on-axis field");
    constexpr Complex j{0,1};
    const double radius=std::sqrt(o.area/pi);
    for(double f:{50.,400.,12000.}) for(double z:{.0001,.02,.4,10.}) {
        double k=2*pi*f/a.c;
        auto expected=a.rho*a.c/o.area*(std::exp(-j*k*z)-std::exp(-j*k*std::hypot(z,radius)));
        check(std::abs(point_field(o,f,a,{0,0,z})/expected-1.)<1e-8,"exact finite axial pressure");
    }
    // Independent disk integration in radiator-centred coordinates.
    for(double x:{.015,radius,.073,.12}) {
        double f=1000,k=2*pi*f/a.c;
        Complex expected{};
        constexpr int nr=512, nt=256;
        for(int i=0;i<nr;++i) for(int l=0;l<nt;++l) {
            double r=radius*(i+.5)/nr, t=2*pi*l/nt;
            double d=std::hypot(x-r*std::cos(t),r*std::sin(t),.042);
            expected+=std::exp(-j*k*d)*r/d;
        }
        expected*=j*(a.rho*2*pi*f*radius/(nt*nr*o.area));
        check(std::abs(point_field(o,f,a,{x,0,.042})/expected-1.)<3e-6,"off-axis point pressure");
    }
    o.z=.25;
    check(std::abs(far_field(o,a.c,a,0,0,2.)-Complex{0,1}*p)<1e-12, "axial phase");
    check(far_field(o,a.c,a,180,0,2.) == Complex{}, "rigid baffle");
    o.z=0;
    o.y=.25;
    auto lat=far_field(o,a.c,a,90,0,2.);
    check(std::abs(far_field(o,a.c,a,0,90,2.)-Complex{0,1}*lat)<1e-12, "vertical phase");
    check(std::abs(detail::jinc(3.8317059702075125)) < 1e-14, "first piston null");
    check(detail::jinc(5.)<0, "signed sidelobe");
    Drive lp{1.,0.,100.,Filter::lowpass4}, hp{1.,0.,100.,Filter::highpass4};
    check(std::abs(voltage(lp,100.) + .5)<1e-14, "LR4 at crossover");
    for (double f : {0., 40., 100., 300., 20000.}) {
        check(std::abs(std::abs(voltage(lp,f)+voltage(hp,f))-1.)<1e-14, "LR4 sum");
    }
    lp.filter=Filter::lowpass2;
    check(std::abs(voltage(lp,100.)-Complex{0,-1/std::numbers::sqrt2})<1e-14, "Butterworth");
    check(std::abs(voltage({-1,.0025},100.)-Complex{0,1})<1e-14, "delay and polarity");
}
}

int main() {
    Duct d{};
    d.gap=.0006;
    auto t=transfer(d,1e-5,{});
    const double r=12*1.82e-5*d.length/(d.gap*d.gap*d.area);
    check(std::abs(t.B.real()/r-1)<1e-9, "parallel plate Poiseuille resistance");
    d.loss_curve={{{100,.05}},{{400,.45}}};
    check(std::abs(attenuation(d,200)-.25)<1e-13,"log frequency interpolation");
    check(attenuation(d,20)==.05 && attenuation(d,800)==.45,"curve clamping");
    auto a=transfer(d,350,{});
    d.sheet=100;
    auto b=transfer(d,350,{});
    check(std::abs(b.A*b.D-b.B*b.C-1.)<1e-10,"slit reciprocity");
    check(std::abs((b.B-a.B)/a.D-100./d.area)<1e-8,"sheet in series");
    piston_test();
    duct_test();
    piston_pair();
    field_and_filters();
}
