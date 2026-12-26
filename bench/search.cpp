#include "study.hpp"
#include <chrono>
#include <iostream>
#include <stdexcept>

using namespace acusim;
int main() {
    using Clock=std::chrono::steady_clock;
    for(auto name:{"reflex","tapped","two_way","cardioid"}) {
        J input=parse(execute("example",name));
        Project p=compile(input);
        Study study(p);
        std::vector<double> times[2];
        J baseline=optimize(study,input,false);
        for(int round=0;round<7;++round) for(int j=0;j<2;++j) {
            int fast=(round+j)%2;
            auto start=Clock::now();
            J result=optimize(study,input,fast);
            double ms=std::chrono::duration<double,std::milli>(Clock::now()-start).count();
            times[fast].push_back(ms);
            if(result["values"]!=baseline["values"] || result["best"]!=baseline["best"])
                throw std::runtime_error("search winner changed with acceleration");
        }
        for(auto& t:times) std::sort(t.begin(),t.end());
        std::cout<<name<<" search only, full_ms="<<times[0][3]<<" fast_ms="<<times[1][3]
                 <<" ratio="<<times[0][3]/times[1][3]<<"x\n";
    }
}
