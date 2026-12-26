#include "acusim/bem.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>

using namespace acusim::bem;
using Clock=std::chrono::steady_clock;
int main() {
    // Match field outputs, even though the shared solve also supplies all
    // pairwise pressure loads, which four single-source jobs omit.
    Mesh cabinet=box({.4,.4,.32},6);
    for (auto& f : cabinet.faces) if (f.source>=0) {
        double x=0,y=0;
        for (auto id : f.vertices) {
            x+=cabinet.vertices[id][0];
            y+=cabinet.vertices[id][1];
        }
        f.source=(x>0)+2*(y>0);
    }
    std::array<Mesh,4> solo;
    for (int i=0;i<4;i++) {
        solo[i]=cabinet;
        for (auto& f : solo[i].faces) f.source=f.source==i ? 0 : -1;
    }
    std::vector<Vec3> probes;
    for (int i=-90;i<=90;i++) {
        double a=i*std::numbers::pi/180.;
        probes.push_back({std::sin(a),0,std::cos(a)});
    }
    double max_diff=0;
    std::vector<double> reference,shared;
    for (int trial=0;trial<6;++trial) {
        auto begin=Clock::now();
        std::array<Basis,4> singles;
        for (int i=0;i<4;++i) singles[i]=solve(solo[i],550.,probes);
        auto middle=Clock::now();
        auto batch=solve(cabinet,550.,probes);
        auto end=Clock::now();
        for (size_t d=0;d<probes.size();++d) for (int i=0;i<4;++i)
            max_diff=std::max(max_diff,std::abs(singles[i].pressure[d]-batch.pressure[4*d+i]));
        if (trial>0) {
            reference.push_back(std::chrono::duration<double,std::milli>(middle-begin).count());
            shared.push_back(std::chrono::duration<double,std::milli>(end-middle).count());
        }
    }
    std::sort(reference.begin(),reference.end());
    std::sort(shared.begin(),shared.end());
    std::cout<<"BEM panels="<<cabinet.faces.size()<<" patches=4 directions="<<probes.size()
             <<" solo_ms="<<reference[2]<<" shared_ms="<<shared[2]
             <<" speedup="<<reference[2]/shared[2]<<" max_abs_diff="<<max_diff<<'\n';
    if (max_diff>1e-10) throw std::runtime_error("BEM benchmark parity failed");
}
