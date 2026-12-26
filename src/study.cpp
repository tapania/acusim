#include "study.hpp"
#include "acusim/physics.hpp"
#include <numeric>
#include <numbers>
#include <stdexcept>

namespace acusim {
namespace {
constexpr double pi=std::numbers::pi;
double spl(Complex p) {
    double v=std::norm(p);
    if(!std::isfinite(v)) throw std::runtime_error("non-finite pressure");
    return 10*std::log10(std::max(1e-30,v/4e-10));
}
List phasor(Complex z) { return {z.real(),z.imag()}; }
Complex probe(const Radiation& r,const Sample& s,size_t a) {
    Complex sum{};
    for(size_t i=0;i<s.flow.size();++i) sum+=r.field[a*s.flow.size()+i]*s.flow[i];
    return sum;
}
J detail(const Project& p,const Model& m,const Sample& s,const Radiation& r,double hz,double watts) {
    Obj nodes,drivers,ducts,outlets;
    List fields;
    for(size_t a=0;a<p.angles.size();++a) {
        auto pr=probe(r,s,a);
        fields.emplace_back(Obj{{"pa",phasor(pr)},{"spl_db",spl(pr)}});
    }
    for(size_t i=0;i<p.nodes.size();++i) nodes[p.nodes[i]]=phasor(s.pressure[i]);
    for(size_t i=0;i<p.outlets.size();++i) outlets[p.outlets[i]]=phasor(s.flow[i]);
    for(size_t i=0;i<p.drivers.size();++i) {
        auto& d=m.drivers[i];
        auto u=physics::voltage(d.drive,hz);
        Obj dr{{"velocity_m_s",phasor(s.velocity[i])},
               {"peak_mm",std::abs(s.velocity[i])*1000*std::numbers::sqrt2/(2*pi*hz)}};
        if(d.bl>0) {
            dr["current_a"]=phasor(s.current[i]);
            dr["watts"]=std::real(u*std::conj(s.current[i]));
            dr["z_ohm"]=std::abs(s.current[i])>1e-25 ? J(phasor(u/s.current[i])) : J();
        }
        drivers[p.drivers[i]]=std::move(dr);
    }
    for(size_t i=0;i<p.ducts.size();++i) {
        auto& d=m.ducts[i];
        ducts[p.ducts[i]]=Obj{{"in_m3_s",phasor(s.duct_in[i])},{"out_m3_s",phasor(s.duct_out[i])},
             {"peak_m_s",std::numbers::sqrt2*std::max(std::abs(s.duct_in[i])/d.area,
                                                     std::abs(s.duct_out[i])/d.end_area)}};
    }
    return Obj{{"hz",hz},{"fields",std::move(fields)},{"nodes_pa",std::move(nodes)},
               {"drivers",std::move(drivers)},{"outlets_m3_s",std::move(outlets)},
               {"ducts",std::move(ducts)},{"watts",watts}};
}
}
Study::Study(const Project& design):p(design),basis(p.hz.size()) {
    // Interleave extremes and midpoints. A partial nonnegative objective
    // provides a lower bound before visiting every frequency.
    order.push_back(0);
    int last=int(p.hz.size())-1;
    if(last>0) order.push_back(last);
    std::vector<std::pair<int,int>> q{{0,last}};
    for(size_t i=0;i<q.size();++i) {
        auto [a,b]=q[i]; if(b-a<2)continue;
        int mid=(a+b)/2; order.push_back(mid);
        q.emplace_back(a,mid); q.emplace_back(mid,b);
    }
    auto& m=p.model;
    const auto n=m.outlets.size();
    std::vector<bem::Vec3> dirs;
    for(auto [az,el]:p.angles) {
        az*=pi/180; el*=pi/180;
        dirs.push_back({std::sin(az)*std::cos(el),std::sin(el),std::cos(az)*std::cos(el)});
    }
    if(n*p.angles.size()*p.hz.size()+(p.mesh?n*n*p.hz.size():0)>8000000)
        throw std::invalid_argument("radiation cache too large, split this sweep");
    parallel(p.threads,int(basis.size()),[&](int,int k){
        auto& r=basis[k];
        double f=p.hz[k];
        if(p.mesh) {
            auto b=bem::solve(*p.mesh,f,dirs,p.distance,m.air.rho,m.air.c);
            if(size_t(b.sources)!=n) throw std::runtime_error("BEM outlet count mismatch");
            // Unit patch speed -> unit volume velocity, independently per column.
            for(auto* a:{&b.loading,&b.pressure})
                for(size_t i=0;i<a->size();++i) (*a)[i]/=b.area[i%n];
            r.load=std::move(b.loading);
            r.field=std::move(b.pressure);
            if(k==0) {
                Obj patch;
                for(size_t i=0;i<n;++i) patch[p.outlets[i]]=b.area[i]*10000;
                metadata={{"patch_cm2",patch},{"faces",int(p.mesh->faces.size())},
                          {"max_edge_m",b.max_edge},{"elements_per_shortest_wavelength",m.air.c/(p.hz.back()*b.max_edge)}};
            }
        } else {
            r.field.reserve(n*p.angles.size());
            for(auto [az,el]:p.angles) for(auto& o:m.outlets)
                r.field.push_back(physics::far_field(o,f,m.air,az,el,p.distance));
        }
    });
}
Obj Score::summary() const {
    return {{"air_litres",litres},{"feasible",violation==0},{"worst_fraction_over_limit",violation},
            {"rmse_db",std::sqrt(squared/count)},{"min_db",low},{"max_db",high},
            {"max_peak_mm",peak_mm},{"max_duct_m_s",speed},{"max_w",watts},
            {"frequencies",count},{"pivoted_solves",pivoted}};
}
void Trial::set(const Project& p,const std::vector<double>& x) {
    for(size_t i=0;i<x.size();++i) p.knobs[i].apply(model,x[i]);
    if(!drives) net.retune(model);
}
Score Trial::evaluate(const Study& study,const Score* cutoff,List* rows,bool reference) {
    const Project& p=study.p;
    Score score;
    auto limit=[&](double value,double maximum) {
        if(!std::isfinite(value)) throw std::runtime_error("non-finite metric");
        if(maximum>0) score.violation=std::max(score.violation,value/maximum-1);
    };
    for(auto& node:model.nodes) score.litres+=1000*node.volume;
    for(auto& d:model.ducts) {
        double a=d.area,b=d.end_area,mean=a;
        if(d.shape==Shape::conical) mean=(a+b+std::sqrt(a*b))/3;
        if(d.shape==Shape::exponential && a!=b)
            mean=std::abs(a-b)<a*1e-8?(a+b)/2:(b-a)/std::log(b/a);
        score.litres+=1000*d.length*mean;
    }
    limit(score.litres,p.litres);
    for(size_t t=0;t<p.hz.size();++t) {
        const size_t k=rows?t:study.order[t];
        double f=p.hz[k];
        auto& r=study.basis[k];
        if(drives) drives->mix(k,f,model,sample);
        else {
            if(p.mesh) net.solve_loaded(f,sample,r.load);
            else net.solve(f,sample,reference);
            score.pivoted+=net.used_reference();
        }
        double level=spl(probe(r,sample,0));
        score.low=std::min(score.low,level);
        score.high=std::max(score.high,level);
        double contribution=0;
        for(size_t a=0;a<p.offsets.size();++a) {
            double err=(a?spl(probe(r,sample,a)):level)-p.target[k]-p.offsets[a];
            contribution+=err*err;
        }
        score.squared+=contribution/p.offsets.size();
        double power=0;
        for(size_t i=0;i<model.drivers.size();++i) {
            auto& d=model.drivers[i];
            auto v=physics::voltage(d.drive,f);
            power+=std::real(v*std::conj(sample.current[i]));
            double peak=std::abs(sample.velocity[i])*(1000*std::numbers::sqrt2/(2*pi*f));
            limit(peak,p.xmax[i]);
            score.peak_mm=std::max(score.peak_mm,peak);
        }
        score.watts=std::max(score.watts,power);
        for(size_t i=0;i<model.ducts.size();++i) {
            auto& d=model.ducts[i];
            score.speed=std::max(score.speed,std::numbers::sqrt2*std::max(
                std::abs(sample.duct_in[i])/d.area,std::abs(sample.duct_out[i])/d.end_area));
        }
        limit(score.watts,p.power);
        limit(score.peak_mm,p.excursion);
        limit(score.speed,p.speed);
        ++score.count;
        if(rows) rows->push_back(detail(p,model,sample,r,f,power));
        if(cutoff && !score.better(*cutoff)) break;
    }
    return score;
}

J run(const string& action,const J& input,bool summary) {
    auto p=compile(input);
    Obj answer{{"warnings",p.warnings},{"angles_deg",p.angles},{"distance_m",p.distance},
               {"radiation",p.mesh?"bem":"baffled_pistons"}};
    if(action=="validate") {
        answer["valid"]=true;
        answer["frequency_count"]=int(p.hz.size());
        return answer;
    }
    if(action=="optimize" && p.knobs.empty()) throw std::invalid_argument("optimize requires goal.vary");
    Study study(p);
    if(p.mesh) {
        answer["mesh"]=study.metadata;
        if(study.metadata.at("elements_per_shortest_wavelength").number_value()<6) {
            p.warnings.push_back("Fewer than six elements per shortest wavelength. Refine the mesh.");
            answer["warnings"]=p.warnings;
        }
    }
    if(action=="optimize") {
        J result=optimize(study,input);
        answer.insert(result.object_items().begin(),result.object_items().end());
    } else if(action=="simulate" || action=="reference") {
        List rows;
        Trial sim(p.model);
        answer["summary"]=sim.evaluate(study,nullptr,summary?nullptr:&rows,action=="reference").summary();
        if(!summary) answer["samples"]=std::move(rows);
    } else throw std::invalid_argument("unknown command "+action);
    return answer;
}
}
