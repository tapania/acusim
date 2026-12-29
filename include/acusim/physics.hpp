#pragma once
#include "model.hpp"

#include <algorithm>
#include <stdexcept>
#include <cmath>
#include <cstddef>
#include <numbers>

namespace acusim::physics {

struct Matrix { Complex A, B, C, D; };

namespace detail {
using std::numbers::pi;
inline Complex phase(double angle) { return {std::cos(angle), std::sin(angle)}; }

// Coefficients generated from analytic functions, not external library code.
// Generate with scripts/piston_coefficients.py. Verify with tests/physics.cpp.
inline constexpr double low_r[] = {
    -1.0177153787650415e-10, 1.690827209073287e-09, -2.4621216485166925e-08,
    3.1367553202672344e-07, -3.449648482327412e-06, 3.2360553706356788e-05,
    -0.00025534220138312592, 0.0016665990149337894, -0.008817126112003101,
    0.036873194969128872, -0.11809111262260621, 0.27802882916269211,
    -0.45618194323578487, 0.48768583690382272, -0.31960124417094449,
    0.13953595698899776
};
inline constexpr double low_x[] = {
    -1.6611330189746675e-09, 2.5867517851974043e-08, -3.5120344936606936e-07,
    4.1507780185158471e-06, -4.2074558022335409e-05, 0.00036099305095696753,
    -0.0025807749791719129, 0.015083205301854339, -0.070381284585307402,
    0.25441582237699356, -0.68464033458760754, 1.2981125658533192,
    -1.5996059998977532, 1.1279886240718688, -0.37451775948983468,
    0.072503097093302743
};
inline constexpr double reduced_j[] = {
    9.8408216784486115e-11, -1.4501729700109277e-10, 1.4374922147366603e-10,
    -2.6983417974648372e-10, 5.8588161794262917e-10, -1.3288928125769026e-09,
    3.4822676571458056e-09, -1.0963893524845133e-08, 4.3529775118439854e-08,
    -2.3533620753394894e-07, 1.9629412981434954e-06, -3.1838778793760122e-05,
    0.0017976098833411129, 1.0009070262780821
};
inline constexpr double reduced_y[] = {
    -1.0555534000090123e-10, 1.480228440154207e-10, -1.2958088336856584e-10,
    2.3020341346458776e-10, -4.7660416544301998e-10, 9.9655247393470614e-10,
    -2.3708275950214528e-09, 6.652475965613107e-09, -2.2883551004464179e-08,
    1.0272213590792675e-07, -6.6335685649373673e-07, 7.284807404678455e-06,
    -0.00019242917644108923, 0.046776874027448977
};
inline constexpr double struve_tail[] = {
    -5.5674272792781366e-06, 4.4614916552613523e-06, 2.9588769237065381e-06,
    -2.2352086623594495e-06, -1.607704298671262e-06, 1.3584189440168268e-06,
    -2.9354100610302882e-07, 3.8802936991193473e-07, -6.5704960290387517e-07,
    8.0742957993127782e-07, -1.0669779957945377e-06, 1.5971257774123364e-06,
    -2.72318352286021e-06, 5.5131725782590738e-06, -1.4191478128310315e-05,
    5.235720055082905e-05, -0.00035502001113940721, 0.0095432728603203568,
    0.64148782958544925
};

template<std::size_t N>
inline double poly(double t, const double (&coef)[N]) {
    double y = coef[0];
    for (std::size_t i = 1; i < N; ++i) y = y * t + coef[i];
    return y;
}

// J1(2x) + i Y1(2x) reconstructed from its slowly varying complex amplitude.
inline Complex hankel(double x, double u, double t) {
    return phase(2*x - 3*pi/4) * Complex{poly(t, reduced_j), u * poly(t, reduced_y)}
           / std::sqrt(pi*x);
}

// Dimensionless impedance for x = ka. Factor out leading powers at zero.
inline Complex piston(double x) {
    if (x <= 4) {
        const double t = (x*x)/16 - 0.5;
        return {x*x * poly(t, low_r), x * poly(t, low_x)};
    }
    const double u = 4/x, t = u*u - 0.5;
    const auto h = hankel(x, u, t);
    return {1 - h.real()/x, (h.imag() + poly(t, struve_tail))/x};
}

// Pressure pattern 2 J1(b) / b, including negative lobes.
inline double jinc(double b) {
    const double x = std::abs(b)*0.5;
    if (x <= 4) return 1 - x*x * poly(x*x/16 - 0.5, low_r);
    const double u = 4/x;
    return hankel(x, u, u*u - 0.5).real()/x;
}

struct Pair { Complex ch, sh; };
inline Pair propagation(Complex u) {
    const auto p = phase(u.imag());
    if (u.real() == 0) return {{p.real(), 0}, {0, p.imag()}};
    const double a = std::cosh(u.real()), b = std::sinh(u.real());
    return {{a*p.real(), b*p.imag()}, {b*p.real(), a*p.imag()}};
}

template<class T>
inline void short_series(const T& v, T& s, T& d) {
    // At DC and exponential cutoff the direct formula gives 0/0.
    s = 1. + v * (1./6 + v * (1./120 + v * (1./5040 + v * (1./362880 + v/39916800.))));
    d = 1./3 + v * (1./30 + v * (1./840 + v * (1./45360 + v/3991680.)));
}

} // namespace detail

inline double attenuation(const Duct& duct, double hz) {
    auto& curve=duct.loss_curve;
    if (curve.empty()) return duct.loss;
    auto it=std::lower_bound(curve.begin(),curve.end(),hz,
                             [](auto& row,double f){return row[0]<f;});
    if (it==curve.begin()) return duct.loss+it->at(1);
    if (it==curve.end()) return duct.loss+curve.back()[1];
    auto [a,x]=*(it-1);
    auto [b,y]=*it;
    return duct.loss+std::lerp(x,y,std::log(hz/a)/std::log(b/a));
}

// Parallel isothermal, no-slip plates. Viscous and thermal boundary layers
// affect both propagation and characteristic impedance. Full open slit area.
inline Matrix slit(const Duct& d, double hz, Air air, double loss) {
    constexpr double mu=1.82e-5, pr=.71, gamma=1.4;
    const Complex s{0,2*std::numbers::pi*hz};
    const Complex q=.5*d.gap*std::sqrt(s*air.rho/mu);
    auto correction=[](Complex t) {
        if (std::abs(t)<.01) return t*t*(1./3-t*t*(2./15-17.*t*t/315.));
        return 1.-std::tanh(t)/t;
    };
    const Complex series=s*air.rho/(d.area*correction(q));
    const Complex shunt=s*d.area*(gamma-(gamma-1)*correction(q*std::sqrt(pr)))/
                        (air.rho*air.c*air.c);
    const Complex k=std::sqrt(series*shunt), zc=series/k;
    const auto u=(k+loss)*d.length;
    if (u.real()>700) throw std::invalid_argument("excessive slit attenuation");
    auto [ch,sh]=detail::propagation(u);
    return {ch,sh*zc,sh/zc,ch};
}

// [p_in, U_in] = transfer * [p_out, U_out]. Both flows point downstream.
// Webster equation with symmetric attenuation gamma = loss + i omega/c.
inline Matrix propagation_line(const Duct& duct, double hz, Air air) {
    const double z = air.rho * air.c;
    const double loss=attenuation(duct,hz);
    if (duct.gap) return slit(duct,hz,air,loss);
    const Complex g{loss * duct.length, 2*std::numbers::pi*hz * duct.length / air.c};
    if (duct.shape == Shape::cylinder || duct.area == duct.end_area) {
        const auto [ch, sh] = detail::propagation(g);
        return {ch, sh * (z / duct.area), sh * (duct.area / z), ch};
    }
    const double ratio = std::sqrt(duct.end_area / duct.area);
    const double zmid = z / (ratio * duct.area);
    const bool cone = duct.shape == Shape::conical;
    const double flare = cone ? 0 : std::log(ratio);
    if (loss == 0) {
        // Keep real and imaginary channels separate on the lossless hot path.
        const double kL = g.imag(), v = flare*flare - kL*kL;
        double s, d, ch;
        if (std::abs(v) < .01) {
            detail::short_series(v, s, d);
            ch = s + v*d;
        } else {
            const double a = cone ? kL : std::sqrt(std::abs(v));
            s = v > 0 ? std::sinh(a)/a : std::sin(a)/a;
            ch = v > 0 ? std::cosh(a) : std::cos(a);
            d = (ch-s)/v;
        }
        if (cone) {
            const double spread = (ratio-1)*(ratio-1)/ratio;
            return {s + ratio*v*d, {0, zmid*kL*s}, {0, kL*(s+spread*d)/zmid}, s + v*d/ratio};
        }
        return {ratio*(ch-flare*s), {0,zmid*kL*s}, {0,kL*s/zmid}, (ch+flare*s)/ratio};
    }
    const Complex v = g*g + flare*flare; // squared dimensionless propagation constant
    Complex s, d; // sinh(sqrt(v))/sqrt(v), [cosh(sqrt(v))-s]/v
    if (std::norm(v) < 1e-4) {
        // Covers DC, short ducts and the exponential horn cutoff.
        detail::short_series(v, s, d);
    } else {
        const Complex u = cone ? g : std::sqrt(v);
        const auto [ch, sh] = detail::propagation(u);
        s = sh/u;
        d = (ch-s)/v;
    }
    if (cone) {
        const double spread = (ratio-1)*(ratio-1)/ratio;
        return {s + ratio*v*d, zmid*g*s, g*(s + spread*d)/zmid, s + v*d/ratio};
    }
    const Complex ch = s + v*d;
    return {ratio*(ch - flare*s), zmid*g*s, g*s/zmid, (ch + flare*s)/ratio};
}

inline Matrix transfer(const Duct& duct, double hz, Air air) {
    auto t=propagation_line(duct,hz,air);
    if (duct.sheet) {
        const double r=duct.sheet/duct.area;
        t.A+=r*t.C;
        t.B+=r*t.D;
    }
    return t;
}

// Average pressure per volume velocity of a baffled circular piston.
inline Complex radiation(double area, double hz, Air air) {
    const double ka = (2*hz/air.c) * std::sqrt(std::numbers::pi*area);
    return (air.rho * air.c / area) * detail::piston(ka);
}

// Far-field pressure per volume velocity including phase referenced to origin.
inline Complex far_field(const Outlet& outlet, double hz, Air air,
                         double azimuth_deg, double elevation_deg, double distance_m) {
    if (hz == 0) return {};
    constexpr double rad = std::numbers::pi/180;
    const double el = elevation_deg * rad, az = azimuth_deg * rad;
    const double nx = std::sin(az)*std::cos(el), ny = std::sin(el), nz = std::cos(az)*std::cos(el);
    if (nz < -1e-14) return {};
    const double k = 2*std::numbers::pi*hz/air.c;
    const double b = k * std::sqrt(outlet.area*(nx*nx + ny*ny)/std::numbers::pi);
    const double path = distance_m - nx*outlet.x - ny*outlet.y - nz*outlet.z;
    return Complex{0, air.rho*hz/distance_m * detail::jinc(b)} * detail::phase(-k*path);
}

// Finite circular piston Rayleigh integral, Pa per m^3/s. Integrate concentric
// rings about the probe projection. The full disk portion is analytic and
// partial rings use a sin^2 substitution to smooth both tangencies.
inline Complex point_field(const Outlet& o,double hz,Air air,const std::array<double,3>& p) {
    constexpr double pi=std::numbers::pi;
    const double z=p[2]-o.z, d=std::hypot(p[0]-o.x,p[1]-o.y);
    if(!(z>0 && o.area>0 && air.c>0 && air.rho>0 && hz>0 && std::isfinite(z+d)))
        throw std::invalid_argument("invalid piston point or frequency");
    const double k=2*pi*hz/air.c, a=std::sqrt(o.area/pi);
    const double lo=std::abs(a-d), width=2*std::min(a,d);
    Complex result{};
    if(d<a) {
        const double diff=lo*lo/(std::hypot(z,lo)+z);
        result=Complex{0,2*std::sin(.5*k*diff)}*detail::phase(-k*(z+.5*diff));
    }
    if(width>0) {
        // Positive nodes and weights of Gauss-Legendre order 16.
        constexpr double nodes[]={.09501250983763744,.2816035507792589,.4580167776572274,
            .6178762444026438,.755404408355003,.8656312023878318,.9445750230732326,.9894009349916499};
        constexpr double weights[]={.1894506104550685,.1826034150449236,.1691565193950025,
            .1495959888165767,.1246289712555339,.0951585116824928,.0622535239386479,.0271524594117541};
        if(!(k*width<2048)) throw std::invalid_argument("piston point exceeds quadrature range");
        // Change variables to propagation distance. This removes r/R
        // even at the piston rim as the microphone height tends to zero.
        double start=std::hypot(lo,z);
        double span=width*(2*lo+width)/(std::hypot(lo+width,z)+start);
        int count=3+int(k*span/4);
        double h=pi/(4*count);
        Complex integral{};
        for(int i=0;i<count;++i) for(int n=0;n<8;++n) for(int sign:{-1,1}) {
            double theta=h*(2*i+1+sign*nodes[n]);
            double s=std::sin(theta), c=std::cos(theta);
            double delta=span*s*s, r=std::sqrt(lo*lo+delta*(2*start+delta));
            double angle=std::acos(std::clamp((r*r+(d-a)*(d+a))/(2*r*d),-1.,1.));
            integral+=detail::phase(-k*(start+delta))*(weights[n]*angle*s*c);
        }
        result+=Complex{0,2*h*k*span/pi}*integral;
    }
    return result*(air.rho*air.c/o.area);
}

// Signed RMS gain, delay and analog Butterworth 2 / Linkwitz-Riley 4.
inline Complex voltage(const Drive& drive, double hz) {
    Complex v{drive.volts, 0};
    if (drive.delay != 0) v *= detail::phase(-2*std::numbers::pi*hz*drive.delay);
    if (!drive.sos.empty()) {
        const auto z=detail::phase(-2*std::numbers::pi*hz/drive.fs);
        for (auto& b:drive.sos)
            v *= (b[0]+z*(b[1]+z*b[2])) / (1.+z*(b[4]+z*b[5]));
    }
    if (drive.filter == Filter::none) return v;
    const double x = hz/drive.cutoff;
    const bool high = drive.filter == Filter::highpass2 || drive.filter == Filter::highpass4;
    const Complex h = (high ? -x*x : 1.) / Complex{1 - x*x, std::numbers::sqrt2*x};
    if (drive.filter == Filter::lowpass4 || drive.filter == Filter::highpass4) return v*h*h;
    return v*h;
}

} // namespace acusim::physics
