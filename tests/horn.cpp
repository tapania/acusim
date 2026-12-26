#include "acusim/horn.hpp"
#include "acusim/physics.hpp"
#include <iostream>
#include <stdexcept>
using namespace acusim;
using std::numbers::pi;

namespace {
void check(bool ok,const char* msg) {
    if(!ok) throw std::runtime_error(msg);
}
template<class F> void invalid(F fn) {
    try { fn(); } catch(const std::invalid_argument&) { return; }
    throw std::runtime_error("invalid horn request accepted");
}
void mouth_load() {
    Air air;
    for(double ka:{.0001,.05,.5,1.,2.,4.,8.,12.,24.,32.,60.,80.}) {
        auto z=horn::radiation(ka,12);
        Complex ref=physics::radiation(pi,ka*air.c/(2*pi),air)*pi/(air.rho*air.c);
        check(std::abs(z[0]-ref)<1.e-7,"piston self impedance");
        for(int i=0;i<12;++i) for(int j=0;j<12;++j) {
            check(z[i*12+j]==z[j*12+i],"reciprocity");
            check(std::abs(z[i*12+j].real())<=std::sqrt(z[i*12+i].real()*z[j*12+j].real())+1.e-12,
                  "two-mode passivity");
        }
    }
}
void webster() {
    Air air{1.18,348};
    for(double r:{.025,.10}) for(double hz:{85.,497.,1900.,5000.}) {
        // Exact cylindrical/conical Webster transfer matrix + piston termination.
        horn::Profile h{{{0,.025},{.175,r}},1,224};
        auto g=horn::inspect(h);
        auto tx=physics::transfer({0,1,.175,g.throat_area,g.mouth_area,0,Shape::conical},hz,air);
        auto load=physics::radiation(g.mouth_area,hz,air);
        auto flow=1./(tx.C*load+tx.D),zin=(tx.A*load+tx.B)*flow;
        auto y=horn::solve(h,hz,{1.},1,air);
        check(std::abs(y.impedance/zin-1.)<2e-6,"analytical input impedance");
        check(std::abs(y.mouth[0]*g.mouth_area/g.throat_area/flow-1.)<2e-6,"volume transfer");
    }
}
void probes() {
    Air air;
    horn::Profile h{{{0,.025},{.175,.1}},1,100};
    auto g=horn::inspect(h);
    std::vector<std::array<double,3>> pts{{0,0,.15+1e-8},{.15,0,.001},{0,.08,.23},{.12,.09,.75},
        {0,0,.00001},{.039,.02,.0001},{.10,0,.0001},{.105,0,.001}};
    for(double ka:{.1,10.,40.,79.}) {
        double f=ka*air.c/(.2*pi);
        auto y=horn::solve_points(h,f,pts);
        for(size_t i=0;i<pts.size();++i) {
            // Different quadrature about the probe projection, exact on axis.
            Complex field=physics::point_field({0,g.mouth_area},f,air,pts[i]);
            check(std::abs(y.field[i]/y.mouth[0]*g.throat_area/g.mouth_area-field)
                  <2e-7*std::abs(field),"finite distance Rayleigh integral");
        }
    }
}
void balance() {
    // Independently integrate the far intensity over the forward hemisphere.
    // Includes a contraction, a slope discontinuity and a flared lip.
    horn::Profile h{{{0,.025},{.025,.022},{.12,.045},{.175,.10}},14,90};
    Air air;
    const int n=800;
    std::vector<double> mu;
    for(int i=0;i<=n;++i) mu.push_back(double(i)/n);
    mu.push_back(-1.);
    for(double ka:{.1,2.,3.83170597,6.,11.,16.}) {
        double f=ka*air.c/(.2*pi);
        auto y=horn::solve(h,f,mu,2,air);
        double energy=0;
        for(int i=0;i<=n;++i)
            energy+=(i==0 || i==n?1:i%2?4:2)*std::norm(y.field[i]);
        energy*=2*pi*4/(3*n*air.rho*air.c);
        check(std::abs(energy/y.impedance.real()-1)<2e-6,"solid angle power");
        check(y.field.back()==Complex{},"baffle");
        check(y.power_error<1.e-9,"complex power consistency");
        auto far=horn::solve(h,f,{.7},100000,air);
        auto mic=horn::solve_points(h,f,{{100000*std::sqrt(.51),0,70000}},air);
        check(std::abs(far.field[0]/mic.field[0]-1.)<4e-5,"far limit");
    }
}
}
int main() {
    mouth_load();
    webster();
    probes();
    balance();
    invalid([]{horn::inspect({});});
    invalid([]{horn::inspect({{{0,.025},{0,.025}}});});
    invalid([]{horn::radiation(81.,1);});
    invalid([]{horn::radiation(.2,29);});
    invalid([]{horn::solve({{{0,.03},{.2,.12}}},200.,{2.});});
    invalid([]{horn::solve_points({{{0,.03},{.2,.12}}},200.,{{0,0,-.05}});});
    std::cout<<"horn: analytical load, Webster, Rayleigh, power and input checks passed\n";
}
