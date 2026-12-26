#include "acusim/horn3d.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace acusim;
int main() {
    std::vector<horn3d::Section> loft;
    for(int i=0;i<=7;++i) loft.push_back({.015*i,.05+.016*i,.05+.006*i,2+.25*i});
    auto g=horn3d::loft(loft,4,.006);
    std::vector<bem::Vec3> dirs;
    for(int a=-90;a<=90;++a) dirs.push_back({sin(a*.01745329),0,cos(a*.01745329)});
    horn3d::Response oracle;
    for(bool symmetric:{false,true}) {
        g.symmetry=symmetric;
        auto info=horn3d::inspect(g);
        std::vector<double> times;
        for(int iter=0;iter<3;++iter) {
            auto start=std::chrono::steady_clock::now();
            auto y=horn3d::solve(g,1800,dirs);
            times.push_back(std::chrono::duration<double,std::milli>(
                            std::chrono::steady_clock::now()-start).count());
            if(!symmetric) oracle=y;
            double worst=std::abs(y.impedance/oracle.impedance-1.);
            for(size_t i=0;i<dirs.size();++i)
                worst=std::max(worst,std::abs(y.field[i]/oracle.field[i]-1.));
            if(!(worst<1.e-9)) throw std::runtime_error("horn3d symmetry mismatch");
        }
        std::sort(times.begin(),times.end());
        std::cout<<"horn3d "<<(symmetric?"mirrored":"full")<<" "<<info.faces<<" panels, "
                 <<info.unknowns<<" unknowns, 181 directions: "<<times[1]<<" ms\n";
    }
}
