#include "acusim/horn.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>
using namespace acusim;
int main() {
    // Smooth cone, one CPU, identical frequency/angle grids and physical model.
    std::vector<double> dirs;
    for(int a=0;a<=90;++a) dirs.push_back(std::cos(a*std::numbers::pi/180));
    std::vector<horn::Response> ref;
    for(auto [m,n]:{std::pair{18,96},std::pair{10,48}}) {
        std::vector<double> times;
        double db=0, dz=0;
        for(int iter=0;iter<4;iter++) {
            auto start=std::chrono::steady_clock::now();
            std::vector<horn::Response> batch;
            for(int i=0;i<20;++i)
                batch.push_back(horn::solve({{{0,.025},{.175,.1}},m,n},400+265*i,dirs));
            times.push_back(std::chrono::duration<double,std::milli>(
                std::chrono::steady_clock::now()-start).count());
            if(ref.empty()) ref=batch;
            for(size_t i=0;i<ref.size();++i) {
                dz=std::max(dz,std::abs(batch[i].normalized-ref[i].normalized));
                for(size_t j=0;j<dirs.size();++j)
                    db=std::max(db,std::abs(20*std::log10(std::abs(batch[i].field[j]/ref[i].field[j]))));
            }
        }
        std::sort(times.begin(),times.end());
        std::cout<<"horn "<<m<<" modes x "<<n<<" elements, 20 frequencies x 91 angles: "
                 <<(times[1]+times[2])/2<<" ms, max delta "<<db<<" dB, "<<dz<<" normalized Z\n";
        if(!(db<.1 && dz<.003)) throw std::runtime_error("horn convergence");
    }
}
