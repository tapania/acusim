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
}
J detail(const Project& p,const Model& m,const Sample& s,const Radiation& r,double hz,double watts,
         const std::vector<Complex>* applied) {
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
        auto u=applied?applied->at(i):physics::voltage(d.drive,hz);
        Obj dr{{"velocity_m_s",phasor(s.velocity[i])},
               {"peak_mm",std::abs(s.velocity[i])*1000*std::numbers::sqrt2/(2*pi*hz)}};
        if(d.bl>0) {
            dr["voltage_v"]=phasor(u);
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
    Obj row{{"hz",hz},{"fields",std::move(fields)},{"nodes_pa",std::move(nodes)},
               {"drivers",std::move(drivers)},{"outlets_m3_s",std::move(outlets)},
               {"ducts",std::move(ducts)},{"watts",watts}};
    if(p.horn_area) {
        double area=p.horn_area;
        Complex z=r.load[0]*area/(m.air.rho*m.air.c);
        List mouth;
        for(auto v:r.mouth) mouth.emplace_back(phasor(v));
        Obj horn{{"z_pa_s_m3",phasor(r.load[0])},{"z_normalized",phasor(z)},
                         {"reflection",phasor((z-1.)/(z+1.))},
                         {"radiated_w",r.load[0].real()*std::norm(s.flow[0])},
                         {"throat_peak_m_s",std::numbers::sqrt2*std::abs(s.flow[0])/area}};
        if(p.waveguide || (p.spatial && r.power_error>=0)) horn["normalized_power_error"]=r.power_error;
        if(!mouth.empty()) horn["mouth_velocity_ratio"]=std::move(mouth);
        if(!r.surface.empty()) {
            List pressure;
            for(auto value:r.surface)
                pressure.emplace_back(phasor(value*s.flow[0]*(m.air.rho*m.air.c/area)));
            horn["surface_pa"]=std::move(pressure);
        }
        row["horn"]=std::move(horn);
    }
    return row;
}
Study::Study(const Project& design):p(design) {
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
    if(!p.external.empty()) return;
    generated.resize(p.hz.size());
    auto& m=p.model;
    const auto n=m.outlets.size();
    std::vector<bem::Vec3> dirs;
    for(auto [az,el]:p.angles) {
        az*=pi/180; el*=pi/180;
        dirs.push_back({std::sin(az)*std::cos(el),std::sin(el),std::cos(az)*std::cos(el)});
    }
    if(n*p.angles.size()*p.hz.size()+(p.mesh?n*n*p.hz.size():0)>8000000)
        throw std::invalid_argument("radiation cache too large, split this sweep");
    std::vector<double> cosines;
    int workers=p.threads;
    if(p.waveguide) {
        auto& h=*p.waveguide;
        for(auto d:dirs) cosines.push_back(d[2]);
        auto g=horn::inspect(h);
        metadata={{"modes",h.modes},{"elements",g.elements},{"volume_l",g.volume*1000},
                  {"throat_area_cm2",g.throat_area*1e4},{"mouth_area_cm2",g.mouth_area*1e4},
                  {"elements_per_shortest_wavelength",m.air.c/(g.max_step*p.hz.back())}};
        // Bound simultaneous band factorizations to about 384 MiB.
        size_t bytes=sizeof(Complex)*size_t(2*g.elements+1)*h.modes*(9*h.modes-2);
        workers=std::min(workers,std::max(1,int((384u<<20)/bytes)));
    }
    if(p.spatial) {
        auto g=horn3d::inspect(*p.spatial);
        metadata={{"mount",p.spatial->baffled?"baffle":"free"},{"faces",g.faces},
                  {"unknowns",g.unknowns},{"reflections",g.reflections},{"volume_l",g.volume*1000},
                  {"throat_area_cm2",g.throat_area*1e4},{"max_edge_m",g.max_edge},
                  {"elements_per_shortest_wavelength",m.air.c/(g.max_edge*p.hz.back())}};
        if(g.mouth_area) metadata["mouth_area_cm2"]=g.mouth_area*1e4;
        size_t bytes=sizeof(Complex)*g.unknowns*(g.unknowns+1)+size_t(g.faces)*512;
        workers=std::min(workers,std::max(1,int((384u<<20)/bytes)));
    }
    parallel(workers,int(generated.size()),[&](int,int k){
        auto& r=generated[k];
        double f=p.hz[k];
        if(p.waveguide) {
            auto b=p.points.empty()?horn::solve(*p.waveguide,f,cosines,p.distance,m.air)
                                   :horn::solve_points(*p.waveguide,f,p.points,m.air);
            r.mouth=std::move(b.mouth);
            r.load={b.impedance};
            r.field=std::move(b.field);
            r.power_error=b.power_error;
        } else if(p.spatial) {
            auto b=p.points.empty()?horn3d::solve(*p.spatial,f,dirs,p.distance,m.air)
                                   :horn3d::solve_points(*p.spatial,f,p.points,m.air);
            r.load={b.impedance};
            r.field=std::move(b.field);
            r.power_error=b.velocity.empty()?-1.:b.aperture_power_error;
            if(p.trace) {
                r.mouth=std::move(b.velocity);
                r.surface=std::move(b.pressure);
            }
        } else if(p.mesh) {
            auto b=p.points.empty()?bem::solve(*p.mesh,f,dirs,p.distance,m.air.rho,m.air.c)
                                     :bem::solve_points(*p.mesh,f,p.points,m.air.rho,m.air.c);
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
            if(p.points.empty()) {
                for(auto [az,el]:p.angles) for(auto& o:m.outlets)
                    r.field.push_back(physics::far_field(o,f,m.air,az,el,p.distance));
            } else {
                for(auto& point:p.points) for(auto& o:m.outlets)
                    r.field.push_back(physics::point_field(o,f,m.air,point));
            }
        }
    });
}
Obj Score::summary() const {
    return {{"air_litres",litres},{"feasible",violation==0},{"worst_fraction_over_limit",violation},
            {"rmse_db",std::sqrt(squared/scored)},{"min_db",low},{"max_db",high},
            {"max_peak_mm",peak_mm},{"max_duct_m_s",speed},{"max_w",watts},
            {"frequencies",count},{"in_band",scored},{"pivoted_solves",pivoted}};
}
void Trial::set(const Project& p,const std::vector<double>& x) {
    for(size_t i=0;i<x.size();++i) p.knobs[i].apply(model,x[i]);
    if(!drives) net.retune(model);
}
// Only retain extrema. This keeps diagnose independent of the number of
// frequency samples in the output, including sweeps with many field probes.
struct Diagnostics {
    struct Peak {
        double value=-1e300, hz=0;
        void add(double v,double f) { if(v>value) {value=v; hz=f;} }
        Obj result(double cap=0,double factor=20) const {
            Obj o{{"value",value},{"hz",hz}};
            if(cap>0) {
                o["limit"]=cap;
                o["exceeded"]=value>cap;
                if(value>0) o["margin_db"]=factor*(std::log10(cap)-std::log10(value));
            }
            return o;
        }
    };
    struct Motor { Peak travel, current, voltage; };
    struct Field { Peak high, neg_low, error; };
    std::vector<Motor> motors;
    std::vector<Field> fields;
    std::vector<Peak> speeds;
    Peak power,throat;
    explicit Diagnostics(const Project& p):
        motors(p.drivers.size()),fields(p.angles.size()),speeds(p.ducts.size()) {}

    Obj result(const Project& p) const {
        Obj drivers,ducts;
        List responses;
        for(size_t i=0;i<motors.size();++i) {
            double cap=p.xmax[i];
            if(p.excursion>0 && (!cap || p.excursion<cap)) cap=p.excursion;
            auto& m=motors[i];
            Obj metrics{{"peak_mm",m.travel.result(cap)}};
            if(p.model.drivers[i].bl>0) {
                metrics["rms_a"]=m.current.result(p.imax[i]);
                metrics["rms_v"]=m.voltage.result(p.vmax[i]);
            }
            drivers[p.drivers[i]]=metrics;
        }
        for(size_t i=0;i<speeds.size();++i)
            ducts[p.ducts[i]]=Obj{{"peak_m_s",speeds[i].result(p.speed)}};
        for(size_t a=0;a<fields.size();++a) {
            auto [high,low,err]=fields[a];
            low.value=-low.value;
            Obj item{{"min_db",low.result()},{"max_db",high.result()},
                     {"span_db",high.value-low.value}};
            if(a<p.offsets.size()) item["worst_absolute_error_db"]=err.result();
            if(!p.probes.empty()) item["probe"]=p.probes[a];
            else item["angles_deg"]=p.angles[a];
            responses.push_back(std::move(item));
        }
        Obj out{{"drivers",drivers},{"ducts",ducts},{"responses",responses},
                {"total_w",power.result(p.power,10)},
                {"evaluated_band_hz",List{p.hz[p.band_begin],p.hz[p.band_end-1]}},
                {"limit_sweep_hz",List{p.hz.front(),p.hz.back()}}};
        if(p.horn_area) out["throat_peak_m_s"]=throat.result(p.speed);
        return out;
    }
};

double air_litres(const Project& p,const Model& model) {
    double litres=p.external_litres;
    for(auto& node:model.nodes) litres+=1000*node.volume;
    for(auto& d:model.ducts) {
        double a=d.area,b=d.end_area,mean=a;
        if(d.shape==Shape::conical) mean=(a+b+std::sqrt(a*b))/3;
        if(d.shape==Shape::exponential && a!=b)
            mean=std::abs(a-b)<a*1e-8?(a+b)/2:(b-a)/std::log(b/a);
        litres+=1000*d.length*mean;
    }
    return litres;
}

Score Trial::evaluate(const Study& study,const Score* cutoff,List* rows,bool reference,
                      Diagnostics* feedback,double* response) {
    const Project& p=study.p;
    Score score;
    auto limit=[&](double value,double maximum) {
        if(!std::isfinite(value)) throw std::runtime_error("non-finite metric");
        if(maximum>0) score.violation=std::max(score.violation,value/maximum-1);
    };
    score.litres=air_litres(p,model);
    limit(score.litres,p.litres);
    for(size_t t=0;t<p.hz.size();++t) {
        const size_t k=(rows || feedback)?t:study.order[t];
        double f=p.hz[k];
        auto& r=study.at(k);
        if(drives) drives->mix(k,f,model,sample);
        else {
            if(!r.load.empty()) net.solve_loaded(f,sample,r.load);
            else net.solve(f,sample,reference);
            score.pivoted+=net.used_reference();
        }
        if(response) response[k]=spl(probe(r,sample,0));
        if(k>=p.band_begin && k<p.band_end) {
            ++score.scored;
            double level=response?response[k]:spl(probe(r,sample,0));
            score.low=std::min(score.low,level);
            score.high=std::max(score.high,level);
            double contribution=0;
            size_t count=feedback?p.angles.size():p.offsets.size();
            for(size_t a=0;a<count;++a) {
                double db=a?spl(probe(r,sample,a)):level;
                if(feedback) {
                    feedback->fields[a].high.add(db,f);
                    feedback->fields[a].neg_low.add(-db,f);
                }
                if(a<p.offsets.size()) {
                    double err=db-p.target[k]-p.offsets[a];
                    contribution+=err*err;
                    if(feedback) feedback->fields[a].error.add(std::abs(err),f);
                }
            }
            score.squared+=contribution/p.offsets.size();
        }
        double power=0;
        for(size_t i=0;i<model.drivers.size();++i) {
            auto& d=model.drivers[i];
            auto v=physics::voltage(d.drive,f);
            if(p.vmax[i]) limit(std::abs(v),p.vmax[i]);
            if(p.imax[i]) limit(std::abs(sample.current[i]),p.imax[i]);
            power+=std::real(v*std::conj(sample.current[i]));
            double peak=std::abs(sample.velocity[i])*(1000*std::numbers::sqrt2/(2*pi*f));
            if(feedback) {
                auto& m=feedback->motors[i];
                m.travel.add(peak,f);
                m.current.add(std::abs(sample.current[i]),f);
                m.voltage.add(std::abs(v),f);
            }
            limit(peak,p.xmax[i]);
            score.peak_mm=std::max(score.peak_mm,peak);
        }
        score.watts=std::max(score.watts,power);
        for(size_t i=0;i<model.ducts.size();++i) {
            auto& d=model.ducts[i];
            double speed=std::numbers::sqrt2*std::max(
                std::abs(sample.duct_in[i])/d.area,std::abs(sample.duct_out[i])/d.end_area);
            score.speed=std::max(score.speed,speed);
            if(feedback) feedback->speeds[i].add(speed,f);
        }
        if(p.horn_area) {
            double area=p.horn_area;
            double speed=std::numbers::sqrt2*std::abs(sample.flow[0])/area;
            score.speed=std::max(score.speed,speed);
            if(feedback) feedback->throat.add(speed,f);
        }
        if(feedback) feedback->power.add(power,f);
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
               {"radiation",p.spatial?"horn3d":p.waveguide?"axisymmetric_horn":p.mesh?"bem":"baffled_pistons"}};
    if(!p.points.empty()) {
        answer.erase("angles_deg"); answer.erase("distance_m");
        answer["points_mm"]=input["points_mm"];
        answer["probes"]=p.probes;
    }
    if(!p.external.empty()) {
        answer.erase("angles_deg"); answer.erase("distance_m");
        answer["radiation"]="imported";
        answer["probes"]=p.probes;
    }
    if(action=="horn-mesh") {
        if(!p.spatial) throw std::invalid_argument("horn-mesh requires horn3d");
        auto& g=*p.spatial;
        List vertices,triangles;
        for(auto v:g.mesh.vertices) vertices.emplace_back(List{1000*v[0],1000*v[1],1000*v[2]});
        for(auto f:g.mesh.faces) triangles.emplace_back(List{f.vertices[0],f.vertices[1],f.vertices[2],f.source});
        Obj mesh{{"vertices_mm",std::move(vertices)},{"triangles",std::move(triangles)},
                 {"mount",g.baffled?"baffle":"free"},{"trace",int(p.trace)},{"symmetry",int(g.symmetry)}};
        if(!g.baffled && !horn3d::inspect(g).mouth_area) mesh["volume_l"]=p.external_litres;
        return mesh;
    }
    if(action=="validate") {
        answer["valid"]=true;
        answer["frequency_count"]=int(p.hz.size());
        return answer;
    }
    if(action=="optimize" && p.knobs.empty()) throw std::invalid_argument("optimize requires goal.vary");
    Study study(p);
    if(p.horn_area) answer["horn"]=study.metadata;
    if(p.spatial) {
        double largest=0;
        for(auto& row:study.generated) {
            double resistance=row.load[0].real()*p.horn_area/(p.model.air.c*p.model.air.rho);
            if(row.power_error>=0) largest=std::max(largest,row.power_error/std::max(1e-10,resistance));
        }
        if(largest>.05) {
            p.warnings.push_back("Input and aperture power differ by over 5%. Check horn3d resolution.");
            answer["warnings"]=p.warnings;
        }
    }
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
    } else if(action=="simulate" || action=="reference" || action=="diagnose") {
        List rows;
        Trial sim(p.model);
        std::optional<Diagnostics> feedback;
        if(action=="diagnose") feedback.emplace(p);
        answer["summary"]=sim.evaluate(study,nullptr,(summary || feedback)?nullptr:&rows,
                                       action=="reference",feedback?&*feedback:nullptr).summary();
        if(feedback) answer["diagnostics"]=feedback->result(p);
        else if(!summary) answer["samples"]=std::move(rows);
    } else throw std::invalid_argument("unknown command "+action);
    return answer;
}
}
