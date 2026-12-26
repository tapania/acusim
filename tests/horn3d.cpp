#include "acusim/horn3d.hpp"
#include "acusim/horn.hpp"
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>

using namespace acusim;
using std::numbers::pi;
namespace {
void check(bool ok,const char* why) { if(!ok) throw std::runtime_error(why); }
template<class F> void reject(F f) {
    try { f(); } catch(const std::invalid_argument&) { return; }
    throw std::runtime_error("accepted invalid horn3d input");
}

void piston() {
    // At vanishing depth the uniform inlet approaches a rectangular
    // piston in a baffle. Its Fourier transform is separable in x and y.
    auto g=horn3d::loft({{0,.10,.060,0},{.0001,.10,.060,0}},8);
    double f=950,k=2*pi*f/343;
    auto r=horn3d::solve(g,f,{{0,0,1},{1,0,0},{0,1,0},{.6,.8,0},{0,0,-1}},2);
    auto sinc=[](double t){return sin(t)/t;};
    Complex ax=Complex(0,k)*343.*1.204*std::exp(Complex(0,-2*k))/(4*pi);
    check(std::abs(r.field[0]/ax-1.)<.012,"piston amplitude and phase");
    check(std::abs(r.field[1]/ax-sinc(k*.05))<.012,"horizontal sinc");
    check(std::abs(r.field[2]/ax-sinc(k*.03))<.012,"vertical sinc");
    check(std::abs(r.field[3]/ax-sinc(k*.03)*sinc(k*.024))<.012,"compound angle");
    check(r.field.back()==Complex{},"baffled back");
}

void cone() {
    std::vector<horn3d::Section> w;
    for(int i=0;i<=16;++i) w.push_back({.175*i/16,.05+.15*i/16,.05+.15*i/16});
    auto g=horn3d::loft(w,8);
    auto x=horn::solve({{{0,.025},{.175,.10}},14,96},2000.,{1.,.5,0.});
    auto y=horn3d::solve(g,2000.,{{0,0,1},{std::sqrt(.75),0,.5},{1,0,0}});
    check(std::abs(y.impedance/x.impedance-1.)<.03,"cone impedance vs independent FEM");
    for(size_t i=0;i<x.field.size();++i)
        check(std::abs(y.field[i]/x.field[i]-1.)<.05,"cone field vs independent FEM");
}

void exterior() {
    // Evaluate the same shell in two formulations. Eliminate the fictitious
    // interface and reverse the air walls for the monolithic exterior mesh.
    std::vector<horn3d::Section> wall;
    for(int i=0;i<=12;++i) {
        double t=i/12.;
        wall.push_back({t*.10,.045+t*.095,.045+t*.035});
    }
    auto g=horn3d::loft(wall,6,.017);
    auto b=g;
    b.mesh.faces.clear();
    for(auto f:g.mesh.faces) {
        if(f.source==1) continue;
        if(f.source!=2) std::swap(f.vertices[0],f.vertices[1]);
        else f.source=-1;
        b.mesh.faces.push_back(f);
    }
    std::vector<bem::Vec3> dirs{{0,0,1},{.6,.8,0},{0,0,-1}};
    auto full=bem::solve(b.mesh,850,dirs);
    auto direct=horn3d::solve(b,850,dirs);
    auto coupled=horn3d::solve(g,850,dirs);
    for(size_t i=0;i<dirs.size();++i) {
        check(std::abs(full.pressure[i]/full.area[0]/direct.field[i]-1.)<1e-10,"independent exterior");
        check(std::abs(coupled.field[i]/direct.field[i]-1.)<.1,"transmission vs exterior");
    }
    auto x=horn3d::solve_points(g,850,{{0,0,-.00001},{0,0,.00001},{0,0,500}});
    check(std::abs(x.field[0]/x.field[1]-1.)<.03,"mouth continuity");
    auto y=horn3d::solve(g,850,{{0,0,1}},500);
    check(std::abs(x.field[2]/y.field[0]-1.)<.001,"far limit");
    reject([&]{horn3d::validate_points(g,{{0,0,-.11}});});
    reject([&]{horn3d::validate_points(g,{{0,0,0}});});
    g.mesh.faces.pop_back();
    reject([&]{horn3d::inspect(g);});
}
}
int main() {
    piston();
    cone();
    exterior();
    reject([]{horn3d::loft({{0,.1,.1},{.1,.2,.3}},3);});
    reject([]{horn3d::loft({{0,.1,.1},{0,.2,.3}},4);});
    reject([]{horn3d::loft({{0,.1,.1},{.1,.2,.3}},4,-.01);});
    std::cout<<"horn3d analytical aperture, FEM, exterior and interface checks passed\n";
}
