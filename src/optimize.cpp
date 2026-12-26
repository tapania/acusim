#include "study.hpp"
#include "acusim/physics.hpp"
#include <stdexcept>

namespace acusim {
namespace {
double radical(int n,int base) {
    double x=0,place=1.;
    while(n) { place/=base; x+=place*(n%base); n/=base; }
    return x;
}
using Point=std::vector<double>;
// Every batch mixes a global Halton sequence with bounded local polls.
// Use a fixed batch size independent of thread count for replay.
Point propose(const Project& p,const Point& center,int n,int slot) {
    static constexpr int primes[]{2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53};
    Point x=center;
    double radius=.3*std::pow(.02,double(n)/p.budget);
    for(size_t i=0;i<x.size();++i) {
        auto& k=p.knobs[i];
        double u=radical(n+p.seed,primes[i]);
        if(n<16 || slot%4==0) x[i]=std::lerp(k.low,k.high,u);
        else if(slot%4==1 || slot%4==2) {
            if(i==size_t((n-1)/4)%x.size())
                x[i]=std::clamp(x[i]+(slot%4==1?1:-1)*radius*(k.high-k.low),k.low,k.high);
        } else x[i]=std::clamp(x[i]+(2*u-1)*radius*(k.high-k.low),k.low,k.high);
    }
    return x;
}
}
// For a fixed mechanical, acoustic and electrical plant, build its response
// to each independent unit drive once. Search changes only the multipliers.
DriveBasis::DriveBasis(const Study& study) {
    auto& p=study.p;
    for(auto& k:p.knobs)
        if(!k.path.starts_with("drivers.") ||
           !(k.path.ends_with(".volts") || k.path.ends_with(".cutoff_hz") ||
             k.path.ends_with(".delay_ms"))) return;
    auto model=p.model;
    for(size_t i=0;i<model.drivers.size();++i) if(model.drivers[i].bl>0) {
        active.push_back(i);
        model.drivers[i].drive={0};
    }
    const size_t count=p.hz.size()*active.size();
    size_t width=2*(p.drivers.size()+p.ducts.size())+p.nodes.size()+p.outlets.size();
    if(size_t(p.budget)<4*active.size() || count*(width*sizeof(Complex)+sizeof(Sample)+128)>64000000) return;
    columns.resize(count);
    Network net(model);
    for(size_t a=0;a<active.size();++a) {
        model.drivers[active[a]].drive.volts=1;
        net.retune(model);
        for(size_t k=0;k<p.hz.size();++k) {
            Sample& s=columns[k*active.size()+a];
            if(!study.at(k).load.empty()) net.solve_loaded(p.hz[k],s,study.at(k).load);
            else net.solve(p.hz[k],s);
        }
        model.drivers[active[a]].drive.volts=0;
    }
}
void DriveBasis::mix(size_t k,double hz,const Model& m,Sample& dst) const {
    for(size_t a=0;a<active.size();++a) {
        const auto& src=columns[k*active.size()+a];
        Complex u=physics::voltage(m.drivers[active[a]].drive,hz);
        auto add=[&](auto& y,const auto& x) {
            if(a==0) y.assign(x.size(),Complex{});
            for(size_t i=0;i<x.size();++i) y[i]+=x[i]*u;
        };
        // Node pressures are not needed for scoring. Full replay recovers them.
        add(dst.velocity,src.velocity);
        add(dst.current,src.current);
        add(dst.flow,src.flow);
        add(dst.duct_in,src.duct_in);
        add(dst.duct_out,src.duct_out);
    }
}
J optimize(const Study& study,const J& input,bool accelerate) {
    const auto& p=study.p;
    if(p.knobs.empty()) throw std::invalid_argument("optimize requires goal.vary");
    std::vector<Trial> work;
    for(int t=0;t<p.threads;++t) work.emplace_back(p.model);
    Point best;
    for(auto& k:p.knobs) best.push_back(k.initial);
    Score initial=work.front().evaluate(study), incumbent=initial;
    std::optional<DriveBasis> drives;
    if(accelerate) {
        drives.emplace(study);
        if(!drives->columns.empty())
            for(auto& w:work) w.drives=&*drives;
    }
    long long total=initial.count;
    int pruned=0,rejected=0;
    for(int first=1;first<p.budget;first+=16) {
        int n=std::min(p.budget-first,16);
        std::vector<Point> batch;
        for(int i=0;i<n;++i) batch.push_back(propose(p,best,first+i,i));
        std::vector<Score> scores(n);
        parallel(p.threads,n,[&](int t,int i) {
            auto& w=work[t];
            w.set(p,batch[i]);
            try { scores[i]=w.evaluate(study,accelerate?&incumbent:nullptr); }
            catch(const std::runtime_error&) { scores[i].count=-1; }
        });
        for(int i=0;i<n;++i) {
            const auto& s=scores[i];
            if(s.count<0) { ++rejected; continue; }
            total+=s.count;
            if(size_t(s.count)<p.hz.size()) { ++pruned; continue; }
            if(s.better(incumbent)) { incumbent=s; best=batch[i]; }
        }
    }
    const J winner=tuned(input,p.knobs,best);
    // Recompile the returned JSON, then replay on the augmented equations.
    auto checked=compile(winner);
    Trial verify(checked.model);
    Score replay=verify.evaluate(study,nullptr,nullptr,true);
    auto close=[](double a,double b) {return std::abs(a-b)<1e-6*(1+std::abs(a));};
    if(!close(replay.squared,incumbent.squared) || !close(replay.violation,incumbent.violation) ||
       !close(replay.peak_mm,incumbent.peak_mm) || !close(replay.speed,incumbent.speed) ||
       !close(replay.watts,incumbent.watts))
        throw std::runtime_error("winner did not agree with augmented replay");
    Obj values;
    for(size_t i=0;i<best.size();++i) values[p.knobs[i].path]=best[i];
    return Obj{{"initial",initial.summary()},{"best",replay.summary()},{"values",values},{"design",winner},
               {"search",Obj{{"candidates",p.budget},{"pruned",pruned},{"rejected",rejected},
                   {"unit_drive_solves",drives?int(drives->columns.size()):0},
                   {"scored_frequencies",double(total)},{"full_grid",double(p.hz.size())*p.budget},
                   {"replay","augmented"},{"bem_solves",p.mesh?int(p.hz.size()):0}}}};
}
}
