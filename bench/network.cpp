// Fixed-work paired benchmark. Both paths include all component equations,
// sample reconstruction and residual tests. No parsing or disk I/O timed.
#include "acusim/network.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

using namespace acusim;
namespace {
Model horn(int ducts) {
    Model m;
    m.nodes = {{}, {.012}};
    m.drivers = {Driver{}};
    m.outlets = {Outlet{}};
    double area = m.drivers[0].area;
    int start = 1;
    for (int i = 0; i < ducts; ++i) {
        int end = int(m.nodes.size());
        m.nodes.push_back({});
        double next = m.drivers[0].area*std::pow(8.,double(i+1)/ducts);
        m.ducts.push_back({start,end,1.3/ducts,area,next,0.008,Shape::conical});
        start = end;
        area = next;
    }
    if (ducts) m.outlets.push_back({start,area,.2});
    return m;
}
struct Result { double ns, sum; int fallback; };
Result run(Network& net, const std::vector<double>& freq, int repeats, bool reference) {
    Sample sample;
    net.solve(freq[0],sample,reference);
    double sum = 0;
    int fallback = 0;
    auto begin = std::chrono::steady_clock::now();
    for (int rep=0; rep<repeats; ++rep)
        for (auto f : freq) {
            net.solve(f,sample,reference);
            sum += std::norm(sample.velocity[0])+std::norm(sample.flow.back());
            fallback += net.used_reference() && !reference;
        }
    auto elapsed = std::chrono::steady_clock::now()-begin;
    return {std::chrono::duration<double,std::nano>(elapsed).count()/(freq.size()*repeats),sum,fallback};
}
}

int main() {
    std::vector<double> freq;
    for (int i=0; i<=240; ++i) freq.push_back(20*std::pow(2.,i/48.));
    std::cout << "ducts,fast_ns,reference_ns,speedup,fallbacks,points_per_path_per_round\n";
    for (int n : {0,1,6,24,60}) {
        int repeats = std::max(1,500/(1+n*n/3));
        Network net(horn(n));
        std::vector<double> t[2];
        int fallbacks = 0;
        for (int round=0; round<7; ++round) {
            Result sol[2];
            for (int k=0; k<2; ++k) {
                int ref = ((round+k)&1);
                sol[ref] = run(net,freq,repeats,ref);
                t[ref].push_back(sol[ref].ns);
                fallbacks += sol[ref].fallback;
            }
            if (!(std::abs(sol[0].sum-sol[1].sum) < 1e-8*sol[1].sum))
                throw std::runtime_error("benchmark checksum mismatch");
        }
        for (auto& v : t) std::sort(v.begin(),v.end());
        std::cout << n << ',' << std::fixed << std::setprecision(1) << t[0][3] << ',' << t[1][3]
                  << ',' << std::setprecision(2) << t[1][3]/t[0][3] << ',' << fallbacks << ','
                  << repeats*freq.size() << '\n';
    }
}
