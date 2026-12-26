#pragma once
#include "project.hpp"
#include "acusim/network.hpp"
#include <algorithm>
#include <atomic>
#include <thread>
#include <cmath>

namespace acusim {
J detail(const Project&,const Model&,const Sample&,const Radiation&,double,double,
         const std::vector<Complex>* applied=nullptr);
double air_litres(const Project&,const Model&);
struct Study {
    const Project& p;
    std::vector<Radiation> generated;
    const Radiation& at(size_t k) const {
        return p.external.empty()?generated[k]:p.external[k];
    }
    std::vector<int> order;
    explicit Study(const Project& p);
private:
    void prepare_radiation();
};
std::vector<std::vector<Complex>> crossover_flows(const Study&,const J&);
struct Score {
    double litres=0, squared=0, violation=0, peak_mm=0, speed=0, watts=0, low=1e9, high=-1e9;
    int pivoted=0, count=0, scored=0;
    bool better(const Score& other) const {
        return violation==other.violation ? squared<other.squared : violation<other.violation;
    }
    Obj summary() const;
};
struct DriveBasis {
    std::vector<size_t> active;
    std::vector<Sample> columns;
    explicit DriveBasis(const Study&);
    void mix(size_t k,double hz,const Model&,Sample&) const;
};
struct Diagnostics;
struct Trial {
    const DriveBasis* drives=nullptr;
    Model model;
    Network net;
    Sample sample;
    explicit Trial(const Model& m):model(m),net(m){}
    void set(const Project& p,const std::vector<double>& x);
    Score evaluate(const Study& study, const Score* cutoff=nullptr, List* rows=nullptr,bool reference=false,
                   Diagnostics* feedback=nullptr,double* response=nullptr);
};
J optimize(const Study&,const J&,bool accelerate=true);
template<class F> void parallel(int threads,int count,F f) {
    if (threads==1 || count<2) {
        for(int i=0;i<count;++i) f(0,i);
        return;
    }
    std::atomic<int> next{0};
    std::vector<std::exception_ptr> errors(threads);
    {
        std::vector<std::jthread> workers;
        for(int t=0;t<std::min(threads,count);++t) workers.emplace_back([&,t]{
            try {
                for(int i=next++;i<count;i=next++) f(t,i);
            } catch(...) { errors[t]=std::current_exception(); next=count; }
        });
    }
    for(auto& error:errors) if(error) std::rethrow_exception(error);
}
}
