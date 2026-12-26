#include "acusim/network.hpp"
#include "acusim/physics.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <numbers>
#include <random>
#include <stdexcept>
#include <string>

using namespace acusim;
namespace {
int checked = 0, paired = 0, fallbacks = 0;
void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
    ++checked;
}
void near(Complex a, Complex b, const char* what, double absolute = 1e-12) {
    if (!(std::abs(a-b) <= absolute+1e-8*std::max(std::abs(a),std::abs(b)))) {
        std::cerr << what << ": " << a << " vs " << b << '\n';
        throw std::runtime_error("comparison failed");
    }
    ++checked;
}
void match(const Sample& a, const Sample& b) {
    auto compare = [](auto& x, auto& y, const char* what, double floor) {
        require(x.size()==y.size(), "vector length mismatch");
        for (std::size_t k=0; k<x.size(); ++k) near(x[k], y[k], what, floor);
    };
    compare(a.pressure,b.pressure,"pressure",1e-8);
    compare(a.velocity,b.velocity,"velocity",1e-11);
    compare(a.current,b.current,"current",1e-11);
    compare(a.duct_in,b.duct_in,"inlet flow",1e-13);
    compare(a.duct_out,b.duct_out,"downstream flow",1e-13);
    compare(a.flow,b.flow,"radiated flow",1e-13);
}
void pair_solves(Network& net, double f) {
    Sample a,b;
    net.solve(f,a);
    ++paired;
    fallbacks += net.used_reference();
    net.solve(f,b,true);
    require(net.used_reference(), "explicit reference path");
    match(a,b);
}
Model sealed() {
    Model m;
    m.nodes = {{}, {.005}};
    m.drivers = {Driver{}};
    m.outlets = {Outlet{}};
    return m;
}
void sealed_check() {
    auto m = sealed();
    Network net(m);
    Sample a,b;
    auto d = m.drivers[0];
    for (double f : {10.,40.,70.,100.,400.,800.,2200.,20000.}) {
        net.solve(f,a);
        require(!net.used_reference(), "sealed fast path");
        Complex z = physics::radiation(d.area,f,m.air);
        Complex s{0,2*std::numbers::pi*f};
        double box = m.air.rho*m.air.c*m.air.c/m.nodes[1].volume;
        Complex zm = d.damping+s*d.mass+1./(s*d.compliance)+d.area*d.area*(box/s+z);
        Complex current = d.drive.volts/(d.re+s*d.le+d.bl*d.bl/zm);
        Complex v = d.bl*current/zm;
        near(a.current[0],current,"sealed current");
        near(a.velocity[0],v,"sealed velocity");
        near(a.flow[0],v*d.area,"sealed radiation");
        near(a.pressure[1],-v*d.area*box/s,"rear pressure");
        net.solve_loaded(f,b,{z});
        match(a,b);
    }
}
void dispersive_driver() {
    auto m = sealed();
    auto& d = m.drivers[0];
    d.creep_beta = .11;
    d.creep_hz = 66.;
    d.ke = .04;
    d.l2 = .001;
    d.r2 = 8.;
    Network net(m);
    for (double f : {1., 10., 44., 66., 1000., 12000., 20000.}) {
        // Independent real magnitude/phase decomposition and explicit series loads.
        const double w = 2*std::numbers::pi*f, ratio = d.creep_hz/f;
        const Complex s{0,w};
        const Complex visco{1+.5*d.creep_beta*std::log1p(ratio*ratio),
                            -d.creep_beta*std::atan(ratio)};
        const Complex semi = d.ke*std::sqrt(w/2)*Complex(1.,1.);
        const Complex branch = (s*d.l2*d.r2)/(s*d.l2+d.r2);
        const Complex coil = d.re+s*d.le+(branch*semi)/(branch+semi);
        const double box_k = d.area*d.area*m.air.rho*m.air.c*m.air.c/m.nodes[1].volume;
        const Complex mech = d.damping+s*d.mass+(box_k+1./(d.compliance*visco))/s;
        const Complex input = coil + d.bl*d.bl/mech;
        Sample a;
        net.solve_loaded(f,a,{0.});
        near(a.current[0],d.drive.volts/input,"dispersive current");
        near(a.velocity[0],a.current[0]*d.bl/mech,"dispersive motion");
        require(input.real()>=d.re && mech.real()>=d.damping,"loss sign");
        pair_solves(net,f);
    }
}
void resonances() {
    auto m = sealed();
    m.nodes.push_back({});
    m.outlets[0].node = 2;
    m.ducts = {{0,2,.5,.008,.008,0}};
    Sample a,b;
    Network base(sealed()), net(m);
    base.solve(343,b);
    net.solve(343,a);
    require(net.used_reference(), "half-wave fallback");
    near(a.velocity[0],b.velocity[0],"half-wave input");
    near(a.flow[0],-b.flow[0],"half-wave phase");
    for (double f : {171.5, 343.-1e-7, 343.+1e-7, 686., 1029., 20000.})
        pair_solves(net,f);

    // Lossless passive diaphragm at its free mechanical resonance.
    Driver passive;
    passive.bl = 0;
    passive.damping = 0;
    m.drivers.push_back(passive);
    Network pr(m);
    pr.solve(1/(2*std::numbers::pi*std::sqrt(passive.mass*passive.compliance)),a);
    require(pr.used_reference(), "zero mass-spring impedance fallback");
    near(a.velocity[1],-a.velocity[0],"passive counter-motion");
    near(a.current[1],0.,"passive current");
}
void mutual() {
    auto m = sealed();
    m.nodes.push_back({});
    m.nodes.push_back({.005});
    m.drivers.push_back(m.drivers.front());
    m.drivers[1].front = 2;
    m.drivers[1].back = 3;
    m.outlets.push_back({2,.008,.3});
    Network net(m), single(sealed());
    Sample a,b;
    const Complex z{1000,2500}, mutual{300,-80};
    for (double f : {20.,70.,350.}) {
        net.solve_loaded(f,a,{z,mutual,mutual,z});
        single.solve_loaded(f,b,{z+mutual});
        near(a.velocity[0],b.velocity[0],"even eigenload");
        near(a.velocity[1],b.velocity[0],"even symmetry");
    }
    m.drivers[1].drive.volts *= -1;
    Network odd(m);
    odd.solve_loaded(200,a,{z,mutual,mutual,z});
    single.solve_loaded(200,b,{z-mutual});
    near(a.velocity[0],b.velocity[0],"odd eigenload");
    near(a.velocity[1],-b.velocity[0],"odd symmetry");
}
void power() {
    auto m = sealed();
    m.nodes.push_back({});
    m.nodes.push_back({});
    m.nodes[1].leakage = 3e-7;
    m.ducts = {{1,2,.4,.003,.006,0,Shape::conical},
               {2,3,.2,.006,.02,0,Shape::exponential}};
    m.outlets.push_back({3,.02,.1});
    m.drivers.push_back(Driver{});
    m.drivers.back().bl = 0;
    Network net(m);
    Sample a;
    for (int f=10; f<=600; ++f) {
        net.solve(f,a);
        double input = m.drivers[0].drive.volts*a.current[0].real();
        double lost = m.nodes[1].leakage*std::norm(a.pressure[1]);
        for (std::size_t i=0; i<m.drivers.size(); ++i)
            lost += m.drivers[i].damping*std::norm(a.velocity[i])+m.drivers[i].re*std::norm(a.current[i]);
        for (std::size_t i=0; i<m.outlets.size(); ++i)
            lost += std::real(a.pressure[m.outlets[i].node]*std::conj(a.flow[i]));
        require(std::abs(input-lost)<1e-10*input,"real power");
    }
}
void random_loops() {
    std::mt19937 gen(781921);
    auto pick = [&](int n){ return int(gen()%n); };
    auto u = [&]{ return (1.+pick(100))/100.; };
    for (int trial=0; trial<100; ++trial) {
        auto m = sealed();
        int n = (trial == 0 ? 64 : 3 + pick(12));
        m.nodes.resize(n);
        for (int i=2; i<n; ++i) {
            m.nodes[i].volume = u()*.012;
            m.ducts.push_back({pick(i),i,u()*.5,.002+.006*u(),.002+.016*u(),u()*.02,Shape(pick(3))});
        }
        // Multiple cycles, duplicate edges and differently driven drivers.
        for (int i=0; i<3; ++i) {
            int v = pick(n), w = (v+1+pick(n-1))%n;
            m.ducts.push_back({v,w,.03+u()*.16,.004,.004,.01});
            Driver d;
            d.front = w; d.back = v;
            d.drive = {u()*4-2,u()*.001,80+u()*400,Filter(pick(5))};
            if (i==2) d.bl = 0;
            m.drivers.push_back(d);
        }
        m.outlets.push_back({n-1,.004});
        Network net(m);
        for (int k=0; k<10; ++k)
            pair_solves(net,12.+u()*u()*2000.);
    }
    require(fallbacks < paired/20, "unexpected fallback rate");
}
void invalid() {
    auto expect = [](auto fn) {
        try { fn(); }
        catch (const std::exception&) { return; }
        throw std::runtime_error("expected error");
    };
    Sample s;
    Network net(sealed());
    expect([&]{ net.solve(0,s); });
    expect([&]{ net.solve_loaded(1,s,{}); });
    expect([&]{ net.solve_loaded(1,s,{NAN}); });
    auto m = sealed();
    auto bad_driver = m;
    bad_driver.drivers[0].ke = .1;
    expect([&]{ Network bad(bad_driver); });
    bad_driver = m;
    bad_driver.drivers[0].creep_hz = 1.;
    expect([&]{ Network bad(bad_driver); });
    bad_driver.drivers[0].creep_beta = -1.;
    expect([&]{ Network bad(bad_driver); });
    m.nodes[1].volume = .019;
    m.drivers[0].mass *= 2.;
    m.outlets[0].area *= .75;
    net.retune(m);
    Sample b;
    Network(m).solve(94,b);
    auto changed = m;
    changed.outlets[0].node = 1;
    expect([&]{ net.retune(changed); });
    changed = m;
    std::swap(changed.drivers[0].front,changed.drivers[0].back);
    expect([&]{ net.retune(changed); });
    net.solve(94,s);
    match(s,b); // failed retune leaves the original network intact
    m.nodes.push_back({});
    expect([&]{ net.retune(m); });
    expect([&]{ Network(m).solve(100,s); });
    m.drivers[0].back = -1;
    expect([&]{ Network bad(m); });
    m.nodes.resize(65);
    expect([&]{ Network bad(m); });
}
}
int main() {
    sealed_check();
    dispersive_driver();
    resonances();
    mutual();
    power();
    random_loops();
    invalid();
    std::cout << "Network: " << checked << " checks, " << paired << " paired solves, "
              << fallbacks << " automatic fallbacks\n";
}
