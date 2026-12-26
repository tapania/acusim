#include "acusim/bem.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>

using namespace acusim::bem;
using C=std::complex<double>;
constexpr C j(0,1);
constexpr double pi=std::numbers::pi;
void check(bool pass,const char* why) {
    if (!pass) throw std::runtime_error(why);
}
template<class F> void reject(F attempt) {
    try { attempt(); }
    catch (const std::invalid_argument&) { return; }
    throw std::runtime_error("invalid input accepted");
}
Mesh sphere(int n,double radius) {
    Mesh m=box({1.,1.,1.},n);
    for (auto& v : m.vertices) {
        double r=std::hypot(v[0],v[1],v[2]);
        for (auto& x : v) x*=radius/r;
    }
    for (auto& f : m.faces) f.source=0;
    return m;
}
int main() {
    // At r=a, -dp/dr = j*rho*omega, p(r) = p(a) a exp(-jk(r-a))/r.
    const std::vector<Vec3> dirs={{1,0,0},{.4,.7,-.1},{0,0,1},{0,0,-1}};
    constexpr double radius=.12,rho=1.204,c=343.,distance=2.1;
    for (double ka : {.3,1.5,2.4}) {
        C z=rho*c*j*ka/(1.+j*ka);
        C p=z*radius/distance*std::exp(-j*(ka*(distance/radius-1)));
        double prev=2.;
        for (int n : {2,4,6}) {
            auto result=solve(sphere(n,radius),ka*c/(2*pi*radius),dirs,distance,rho,c);
            double load_error=std::abs(result.loading[0]/z-1.), field_error=0;
            for (auto v : result.pressure) field_error=std::max(field_error,std::abs(v/p-1.));
            std::cout<<"ka="<<ka<<" panels="<<12*n*n<<" relative Z err="<<load_error
                     <<" far err="<<field_error<<'\n';
            check(field_error<prev,"sphere refinement did not improve field");
            prev=field_error;
            if (n==6) check(load_error<.01 && field_error<.03,"sphere accuracy failed");
        }
    }

    // Independent finite range pulsating sphere solution at two radii.
    const std::vector<Vec3> xyz={{0,0,.18},{.2,0,.15},{-.31,.11,.08}};
    for(double ka:{.3,1.5,2.4}) {
        auto body=sphere(6,radius);
        auto near=solve_points(body,ka*c/(2*pi*radius),xyz);
        C z=rho*c*j*ka/(1.+j*ka);
        for(size_t k=0;k<xyz.size();++k) {
            double r=std::hypot(xyz[k][0],xyz[k][1],xyz[k][2]);
            C exact=z*radius/r*std::exp(-j*(ka*(r/radius-1)));
            check(std::abs(near.pressure[k]/exact-1.)<.035,"finite pulsating sphere");
        }
    }

    auto box1=box({.4,.2,.3},4), box2=box1;
    for (auto& face : box2.faces) {
        double x=0;
        for (int i : face.vertices) x+=box2.vertices[i][0];
        if (x>0 && face.source==0) face.source=1;
    }
    reject([&]{solve_points(box1,100,{{0,0,0}});});
    reject([&]{solve_points(box1,100,{{0,0,.15}});});
    reject([&]{solve_points(box1,100,{{.2,.1,.15}});});
    auto finite=solve_points(box1,400,{{0,0,1000}});
    auto distant=solve(box1,400,{{0,0,1}},1000);
    check(std::abs(finite.pressure[0]/distant.pressure[0]-1.)<.001,"finite vs far");
    auto one=solve(box1,400,dirs), two=solve(box2,400,dirs);
    check(two.sources==2 && two.area.size()==2 && two.pressure.size()==8,"wrong basis size");
    for (auto a : two.area) check(std::abs(a-.01)<1.e-12,"wrong area");
    for (int d=0;d<4;++d) check(std::abs(two.pressure[d*2]+two.pressure[d*2+1]-one.pressure[d])<1e-10,"field superposition");
    C total=0.;
    for (auto z : two.loading) total+=z/2.;
    check(std::abs(total-one.loading[0])<1e-10,"load superposition");
    check(std::abs(two.loading[1]-two.loading[2])<1e-10,"box half-turn symmetry");
    check(std::abs(one.pressure[2])>std::abs(one.pressure[3]),"wrong front/back orientation");
    // Monopole limit in free space.
    auto low=solve(box1,1.,dirs);
    C mono=j*(2*pi*rho)*low.area[0]/(4*pi);
    for (auto p : low.pressure) check(std::abs(p/mono-1.)<.03,"monopole limit");
    // Translation changes phase only, using the global coordinate origin.
    for (auto& v : box2.vertices) v[2]+=.2;
    auto offset=solve(box2,400,dirs);
    check(std::abs(offset.pressure[4]/two.pressure[4]-std::exp(j*(2*pi*400*.2/c)))<1e-10,"translation phase");
    // Shift off the rotational axis so that a full dense solve is needed.
    for (auto& v : box2.vertices) v[0]+=.01;
    auto dense=solve(box2,400,dirs);
    for (size_t t=0;t<dense.loading.size();++t)
        check(std::abs(dense.loading[t]-two.loading[t])<1e-10,"dense vs paired loading");
    for (int t=0;t<2;++t)
        check(std::abs(dense.pressure[4+t]-offset.pressure[4+t])<1e-10,"dense vs paired field");
    auto info=inspect(box2);
    check(info.sources==2 && std::abs(info.area[0]-two.area[0])<1e-12 && info.max_edge>0,"mesh inspection");
    reject([&]{solve(box1,0,dirs);});
    reject([&]{solve(box1,1,{{0,0,0}});});
    for (auto& face : box1.faces) std::swap(face.vertices[0],face.vertices[1]);
    reject([&]{solve(box1,100,dirs);});
    box2.faces.pop_back();
    reject([&]{inspect(box2);});
    std::cout<<"BEM tests passed\n";
}
