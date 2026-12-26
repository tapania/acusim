#include "study.hpp"
#include <numbers>
#include <stdexcept>
#include <string_view>

namespace acusim {
namespace {
using C=Complex;
using Vector=std::vector<C>;
constexpr double pi=std::numbers::pi;

void require(bool ok,const string& msg) {
    if(!ok) throw std::invalid_argument("crossover: "+msg);
}
void keys(const J& object,std::initializer_list<std::string_view> names) {
    require(object.is_object(),"expected an object");
    for(auto& [key,v]:object.object_items())
        require(std::find(names.begin(),names.end(),key)!=names.end(),"unknown key "+key);
}
double number(const J& object,const string& name,double fallback=0,bool allow_zero=false) {
    if(!object.object_items().contains(name)) return fallback;
    double v=object[name].number_value();
    require(object[name].is_number() && v>=(allow_zero?0.:1e-12) && v<=1e9,"invalid "+name);
    return v;
}
void check_id(const string& id) {
    require(!id.empty() && id.find_first_not_of(
        "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_-")==string::npos,
        "expected simple part and node IDs");
}
List pair(C z) {
    if(!std::isfinite(z.real()) || !std::isfinite(z.imag()))
        throw std::runtime_error("nonfinite crossover result");
    return {z.real(),z.imag()};
}

struct Port { size_t a,b; };
struct Element {
    string name;
    Port port;
    double r,l,c,limit;
    C admittance(double w) const { return 1./C(r,l*w-(c?1/(w*c):0)); }
};
struct Circuit {
    double voltage,rs,min_z,max_i;
    std::vector<size_t> active;
    std::vector<Port> terminals;
    std::vector<Element> parts;
    std::map<string,size_t> indices{{"0",0},{"in",1}};

    Circuit(const Project& p,const J& job) {
        keys(job,{"connections","parts","source_v_rms","source_ohm","min_ohm","max_a_rms"});
        voltage=number(job,"source_v_rms",2.83);
        rs=number(job,"source_ohm",0,true);
        min_z=number(job,"min_ohm");
        max_i=number(job,"max_a_rms");
        std::vector<Port> edges;
        auto node=[&](const J& j) {
            auto& id=j.string_value();
            check_id(id);
            return indices.emplace(id,indices.size()).first->second;
        };
        auto connect=[&](const J& a,const J& b) {
            Port port{node(a),node(b)};
            require(port.a!=port.b,"shorted terminals");
            edges.push_back(port);
            return port;
        };
        auto& wires=job["connections"];
        for(size_t i=0;i<p.drivers.size();++i) if(p.model.drivers[i].bl>0) {
            auto& port=wires[p.drivers[i]];
            require(port.array_items().size()==2,"need [positive,negative] nodes for "+p.drivers[i]);
            terminals.push_back(connect(port[0],port[1]));
            active.push_back(i);
        }
        require(wires.object_items().size()==active.size(),"wire only active drivers");
        require(active.size()<=16,"at most 16 active drivers");
        auto& elements=job["parts"];
        require(!job.object_items().contains("parts") || elements.is_object(),"parts must be an object");
        require(elements.object_items().size()<=128,"at most 128 passive parts");
        for(auto& [id,v]:elements.object_items()) {
            check_id(id);
            keys(v,{"from","to","r_ohm","l_mH","c_uF","max_w"});
            double r=number(v,"r_ohm",0,true),l=number(v,"l_mH")*.001,c=number(v,"c_uF")*1e-6;
            require((r>0 || l>0 || c>0) && !(l && c),
                    id+" requires an R, L or C. Use r_ohm for series loss.");
            parts.push_back({id,connect(v["from"],v["to"]),r,l,c,number(v,"max_w")});
        }
        require(indices.size()<=64,"at most 64 electrical nodes");
        std::vector<int> degree(indices.size()),seen(indices.size());
        for(auto [a,b]:edges) { ++degree[a]; ++degree[b]; }
        seen[1]=1;
        for(size_t i=0;i<indices.size();++i)
            for(auto [a,b]:edges) if(seen[a] || seen[b]) seen[a]=seen[b]=1;
        for(auto& [id,i]:indices) {
            require(seen[i],"no path from in to "+id);
            require(i<2 || degree[i]>1,"dangling node "+id);
        }
    }
};

// Complex modified nodal analysis. Index zero is the independent source
// current, so an ideal voltage source requires no large conductance.
struct Matrix {
    size_t n;
    Vector cells;
    explicit Matrix(size_t count):n(count),cells(n*(n+1)) {}
    C& at(size_t r,size_t c) { return cells[r*(n+1)+c]; }
    C& answer(size_t i) { return at(i,n); }
    C drop(Port p) { return (p.a?answer(p.a):C{})-(p.b?answer(p.b):C{}); }
    void stamp(Port row,Port column,C y) {
        if(row.a && column.a) at(row.a,column.a)+=y;
        if(row.b && column.b) at(row.b,column.b)+=y;
        if(row.a && column.b) at(row.a,column.b)-=y;
        if(row.b && column.a) at(row.b,column.a)-=y;
    }
    void solve(double f) {
        auto check=[&](bool ok) {
            if(!ok) throw std::runtime_error("singular or ill-conditioned crossover at "+
                                             std::to_string(f)+" Hz");
        };
        for(size_t i=0;i<n;++i) {
            double scale=0;
            for(size_t j=0;j<n;++j) scale=std::max(scale,std::abs(at(i,j)));
            check(scale>0 && std::isfinite(scale));
            for(size_t j=0;j<=n;++j) at(i,j)/=scale;
        }
        for(size_t i=0;i<n;++i) {
            size_t pivot=i;
            for(size_t j=i+1;j<n;++j)
                if(std::norm(at(j,i))>std::norm(at(pivot,i))) pivot=j;
            check(std::abs(at(pivot,i))>1.e-13);
            if(pivot!=i) for(size_t j=i;j<=n;++j) std::swap(at(pivot,j),at(i,j));
            C inv=1./at(i,i);
            for(size_t j=i+1;j<n;++j) if(at(j,i)!=C{}) {
                C factor=at(j,i)*inv;
                for(size_t k=i+1;k<=n;++k) at(j,k)-=factor*at(i,k);
            }
        }
        for(size_t i=n;i--;) {
            for(size_t j=i+1;j<n;++j) answer(i)-=at(i,j)*answer(j);
            answer(i)/=at(i,i);
            check(std::isfinite(std::abs(answer(i))));
        }
    }
};

struct Sweep {
    const Study& study;
    const Circuit& c;
    std::vector<Network> channels;
    std::vector<Sample> basis;
    Sample sample;
    Matrix m,plant;
    Vector applied,part_current;
    int pivoted=0;

    Sweep(const Study& s,const Circuit& circuit):
        study(s),c(circuit),basis(c.active.size()),m(c.indices.size()),plant(m.n),
        applied(s.p.drivers.size()),part_current(c.parts.size()) {
        Model model=s.p.model;
        for(auto& d:model.drivers) d.drive={0};
        for(auto i:c.active) {
            model.drivers[i].drive.volts=1;
            channels.emplace_back(model);
            model.drivers[i].drive.volts=0;
        }
    }

    void prepare(size_t k) {
        double f=study.p.hz[k];
        auto& load=study.at(k).load;
        std::fill(plant.cells.begin(),plant.cells.end(),C{});
        plant.at(0,0)=c.rs;
        plant.at(0,1)=1;
        plant.at(1,0)=-1;
        plant.answer(0)=c.voltage;
        // Column j includes ALL coil currents with driver j at 1 V and the
        // remaining terminals at 0 V. Preserve off-diagonal mutual loading.
        for(size_t j=0;j<channels.size();++j) {
            auto& n=channels[j];
            if(load.empty()) n.solve(f,basis[j]);
            else n.solve_loaded(f,basis[j],load);
            pivoted+=n.used_reference();
            for(size_t i=0;i<channels.size();++i)
                plant.stamp(c.terminals[i],c.terminals[j],basis[j].current[c.active[i]]);
        }
    }

    void solve(size_t k,bool prepared=false) {
        if(!prepared) prepare(k);
        double f=study.p.hz[k],w=2*pi*f;
        m.cells=plant.cells;
        for(auto& part:c.parts) m.stamp(part.port,part.port,part.admittance(w));
        m.solve(f);
        for(size_t j=0;j<channels.size();++j) {
            C v=applied[c.active[j]]=m.drop(c.terminals[j]);
            auto add=[&](Vector& y,const Vector& x) {
                if(j==0) y.assign(x.size(),C{});
                for(size_t i=0;i<x.size();++i) y[i]+=v*x[i];
            };
            auto& col=basis[j];
            add(sample.current,col.current);
            add(sample.velocity,col.velocity);
            if(!prepared) add(sample.pressure,col.pressure);
            add(sample.flow,col.flow);
            add(sample.duct_in,col.duct_in);
            add(sample.duct_out,col.duct_out);
        }
        // Check the original physical currents independently of the row-scaled solve.
        std::array<C,64> residual{};
        std::array<double,64> scale{};
        auto branch=[&](Port port,C current) {
            residual[port.a]+=current;
            residual[port.b]-=current;
            scale[port.a]+=std::abs(current);
            scale[port.b]+=std::abs(current);
        };
        branch({0,1},m.answer(0));
        for(size_t i=0;i<c.active.size();++i) branch(c.terminals[i],sample.current[c.active[i]]);
        for(size_t i=0;i<c.parts.size();++i) {
            auto& part=c.parts[i];
            part_current[i]=part.admittance(w)*m.drop(part.port);
            branch(part.port,part_current[i]);
        }
        for(size_t i=0;i<m.n;++i)
            if(!(std::abs(residual[i])<=1.e-12+1.e-8*scale[i]))
                throw std::runtime_error("crossover current imbalance at "+std::to_string(f)+" Hz");
    }
};


using Violations=std::map<string,Obj>;

// The full replay and the discrete search use the same physical constraints.
// During search no per-sample JSON is constructed.
double assess(Sweep& x,size_t k,Score& score,Violations* violations=nullptr) {
    auto& p=x.study.p;
    auto& c=x.c;
    auto& s=x.sample;
    double f=p.hz[k];
    auto check=[&](double value,double limit,const char* key,const string* id=nullptr,
                   const char* group="",bool floor=false) {
        if(!std::isfinite(value)) throw std::runtime_error("nonfinite crossover result");
        if(!limit) return;
        double excess=(floor?-1.:1.)*(value/limit-1);
        if(excess>0) {
            score.violation=std::max(score.violation,excess);
            if(!violations) return;
            auto& worst=(*violations)[id?group+*id+"."+key:string(key)];
            if(worst.empty() || excess>worst.at("fraction").number_value())
                worst={{"fraction",excess},{"value",value},{"limit",limit},{"hz",f}};
        }
    };
    if(k==0) check(score.litres,p.litres,"max_litres");
    double amps=std::abs(x.m.answer(0));
    check(amps,c.max_i,"max_a_rms");
    if(amps>1.e-25) check(std::abs(x.m.answer(1))/amps,c.min_z,"min_ohm",nullptr,"",true);
    double watts=0;
    for(size_t i=0;i<p.drivers.size();++i) {
        C v=x.applied[i];
        double peak=std::abs(s.velocity[i])*1000*std::numbers::sqrt2/(2*pi*f);
        score.peak_mm=std::max(score.peak_mm,peak);
        watts+=std::real(v*std::conj(s.current[i]));
        double limit=p.xmax[i];
        if(p.excursion && (!limit || p.excursion<limit)) limit=p.excursion;
        check(peak,limit,"peak_mm",&p.drivers[i],"drivers.");
        check(std::abs(v),p.vmax[i],"max_v_rms",&p.drivers[i],"drivers.");
        check(std::abs(s.current[i]),p.imax[i],"max_a_rms",&p.drivers[i],"drivers.");
    }
    score.watts=std::max(score.watts,watts);
    check(watts,p.power,"max_w");
    for(size_t i=0;i<c.parts.size();++i) {
        auto& part=c.parts[i];
        check(std::norm(x.part_current[i])*part.r,part.limit,"max_w",&part.name,"parts.");
    }
    for(size_t i=0;i<p.ducts.size();++i) {
        auto& d=p.model.ducts[i];
        double speed=std::numbers::sqrt2*std::max(std::abs(s.duct_in[i])/d.area,
                                                 std::abs(s.duct_out[i])/d.end_area);
        score.speed=std::max(score.speed,speed);
        check(speed,p.speed,"peak_m_s",&p.ducts[i],"ducts.");
    }
    if(p.waveguide) {
        double area=pi*std::pow(p.waveguide->wall.front().radius,2);
        double speed=std::numbers::sqrt2*std::abs(s.flow[0])/area;
        score.speed=std::max(score.speed,speed);
        check(speed,p.speed,"horn.throat_peak_m_s");
    }
    if(k>=p.band_begin && k<p.band_end) {
        auto& field=x.study.at(k).field;
        for(size_t a=0;a<p.offsets.size();++a) {
            C pa{};
            for(size_t i=0;i<s.flow.size();++i) pa+=field[a*s.flow.size()+i]*s.flow[i];
            double db=10*std::log10(std::max(1.e-30,std::norm(pa)/4.e-10));
            if(!std::isfinite(std::norm(pa))) throw std::runtime_error("nonfinite crossover pressure");
            if(!a) {
                score.low=std::min(db,score.low);
                score.high=std::max(db,score.high);
            }
            double err=db-p.target[k]-p.offsets[a];
            score.squared+=err*err/p.offsets.size();
        }
        ++score.scored;
    }
    ++score.count;
    return watts;
}

// Visit the Cartesian product once per frequency. Every combination reuses
// the same driver admittance matrix and acoustic unit-voltage solutions.
J select_parts(const J& input,const Study& study,Circuit& c) {
    struct Axis {
        string path,id,key;
        double* slot;
        double scale;
        std::vector<double> values;
    };
    std::vector<Axis> axes;
    size_t count=1,initial=0;
    auto& choices=input["vary"].object_items();
    require(!choices.empty(),"vary needs component choices");
    for(auto& [path,list]:choices) {
        auto end=path.find('.',6);
        require(path.starts_with("parts.") && end!=string::npos,"expected parts.ID.FIELD");
        string id=path.substr(6,end-6),key=path.substr(end+1);
        auto& old=input["parts"][id][key];
        require(old.is_number() && (key=="r_ohm" || key=="l_mH" || key=="c_uF"),
                "vary needs existing R, L or C values");
        auto part=std::find_if(c.parts.begin(),c.parts.end(),[&](auto& el){return el.name==id;});
        Axis axis{path,id,key,&part->r,1,{}};
        if(key=="l_mH") { axis.slot=&part->l; axis.scale=1.e-3; }
        if(key=="c_uF") { axis.slot=&part->c; axis.scale=1.e-6; }
        double low=key=="r_ohm" && (part->l || part->c)?0:1.e-12;
        auto& values=list.array_items();
        require(values.size()>=2 && values.size()<=4096/count,"need 2+ choices and at most 4096 combinations");
        bool found=false;
        for(auto& v:values) {
            double x=v.number_value();
            require(v.is_number() && x>=low && x<=1.e9 &&
                    (axis.values.empty() || x>axis.values.back()),"choices must be valid and strictly increasing");
            if(v==old) { initial+=count*axis.values.size(); found=true; }
            axis.values.push_back(x);
        }
        require(found,"include the initial value for "+path);
        count*=values.size();
        axes.push_back(std::move(axis));
    }
    auto& p=study.p;
    const size_t n=c.indices.size();
    require(p.hz.size()*count<=std::min(size_t(2000000),size_t(500000000)/(n*n*n)),
            "reduce frequencies, circuit size or number of combinations");
    auto apply=[&](size_t index,Obj* values=nullptr,Obj* parts=nullptr) {
        for(auto& a:axes) {
            double x=a.values[index%a.values.size()];
            index/=a.values.size();
            *a.slot=x*a.scale;
            if(values) {
                (*values)[a.path]=x;
                Obj el=parts->at(a.id).object_items();
                el[a.key]=x;
                (*parts)[a.id]=std::move(el);
            }
        }
    };
    Sweep sweep(study,c);
    std::vector<Score> scores(count);
    double volume=air_litres(p,p.model);
    for(auto& score:scores) score.litres=volume;
    int rejected=0;
    for(size_t k=0;k<p.hz.size();++k) {
        sweep.prepare(k);
        for(size_t i=0;i<count;++i) if(scores[i].count>=0) {
            apply(i);
            try {
                sweep.solve(k,true);
                assess(sweep,k,scores[i]);
            } catch(const std::runtime_error&) {
                if(i==initial) throw;
                scores[i].count=-1;
                ++rejected;
            }
        }
    }
    size_t best=initial;
    for(size_t i=0;i<count;++i)
        if(scores[i].count>=0 && scores[i].better(scores[best])) best=i;
    Obj job=input.object_items(),parts=input["parts"].object_items(),values;
    apply(best,&values,&parts);
    job.erase("vary");
    job["parts"]=std::move(parts);
    scores[initial].pivoted=sweep.pivoted;
    return Obj{{"job",std::move(job)},{"values",std::move(values)},
               {"initial",scores[initial].summary()},{"candidates",int(count)},
               {"unit_drive_solves",int(c.active.size()*p.hz.size())},{"rejected",rejected}};
}

struct Extreme {
    double value=0,hz=0;
    void peak(double x,double f) {
        if(!std::isfinite(x)) throw std::runtime_error("nonfinite crossover metric");
        if(hz==0 || x>value) { value=x; hz=f; }
    }
    J result(double sign=1) const {
        return hz ? J(Obj{{"value",sign*value},{"hz",hz}}) : J();
    }
};
}

std::vector<std::vector<Complex>> crossover_flows(const Study& study,const J& circuit) {
    Circuit c(study.p,circuit);
    Sweep sweep(study,c);
    std::vector<Vector> result(study.p.hz.size());
    for(size_t k=0;k<result.size();++k) {
        sweep.solve(k);
        result[k]=sweep.sample.flow;
    }
    return result;
}

J crossover(const J& input) {
    Project p=compile(input["design"]);
    Obj job=input.object_items();
    job.erase("design");
    job.erase("vary");
    Circuit c(p,job);
    size_t width=p.nodes.size()+p.ducts.size()+p.drivers.size()+p.outlets.size()+
                 c.parts.size()+c.indices.size()+(1+c.active.size())*p.angles.size();
    require(width*p.hz.size()<=500000,"split the sweep or reduce probe count");
    Study study(p);
    Sweep sweep(study,c);
    J search;
    if(input.object_items().contains("vary")) search=select_parts(input,study,c);
    Score score;
    score.litres=air_litres(p,p.model);
    Extreme min_z,max_i,max_load;
    std::vector<Extreme> dissipation(c.parts.size());
    Violations violations;
    List rows;
    rows.reserve(p.hz.size());
    for(size_t k=0;k<p.hz.size();++k) {
        double f=p.hz[k];
        sweep.solve(k);
        double watts=assess(sweep,k,score,&violations);
        auto& s=sweep.sample;
        auto& r=study.at(k);
        C input_v=sweep.m.answer(1),input_i=sweep.m.answer(0);
        double load=std::real(input_v*std::conj(input_i));
        max_i.peak(std::abs(input_i),f);
        max_load.peak(load,f);
        Obj port{{"voltage_v",pair(input_v)},{"current_a",pair(input_i)},{"watts",load},
                 {"source_loss_w",std::norm(input_i)*c.rs},{"z_ohm",J()},{"phase_deg",J()}};
        if(std::abs(input_i)>1.e-25) {
            C z=input_v/input_i;
            port["z_ohm"]=pair(z);
            if(std::abs(z)>0) port["phase_deg"]=std::arg(z)*180/pi;
            min_z.peak(-std::abs(z),f);
        }
        J result=detail(p,p.model,s,r,f,watts,&sweep.applied);
        Obj row=result.object_items(),parts,nodes,contributions;
        for(auto& [name,index]:c.indices) nodes[name]=pair(index?sweep.m.answer(index):C{});
        for(size_t i=0;i<c.parts.size();++i) {
            auto& part=c.parts[i];
            C current=sweep.part_current[i];
            double power=std::norm(current)*part.r;
            dissipation[i].peak(power,f);
            parts[part.name]=Obj{{"voltage_v",pair(sweep.m.drop(part.port))},
                                  {"current_a",pair(current)},{"watts",power}};
        }
        std::vector<double> energy(p.angles.size());
        for(size_t j=0;j<c.active.size();++j) {
            List pressures;
            auto& flow=sweep.basis[j].flow;
            for(size_t a=0;a<energy.size();++a) {
                C pa{};
                for(size_t i=0;i<flow.size();++i) pa+=flow[i]*r.field[a*flow.size()+i];
                pa*=sweep.applied[c.active[j]];
                pressures.emplace_back(pair(pa));
                energy[a]+=std::norm(pa);
            }
            contributions[p.drivers[c.active[j]]]=std::move(pressures);
        }
        for(double& v:energy) v=10*std::log10(std::max(1.e-30,v/4.e-10));
        row["parts"]=std::move(parts);
        row["input"]=std::move(port);
        row["nodes_v"]=std::move(nodes);
        row["contributions_pa"]=std::move(contributions);
        row["energetic_db"]=std::move(energy);
        rows.emplace_back(std::move(row));
    }
    score.pivoted=sweep.pivoted;
    Obj losses;
    for(size_t i=0;i<c.parts.size();++i) losses[c.parts[i].name]=dissipation[i].result();
    Obj summary=score.summary();
    summary["min_ohm"]=min_z.result(-1);
    summary["max_a_rms"]=max_i.result();
    summary["max_load_w"]=max_load.result();
    summary["part_max_w"]=std::move(losses);
    summary["violations"]=violations;
    p.warnings.push_back("Passive crossover replaces driver gains, delays and filters. Check actual component ratings.");
    Obj output{{"samples",std::move(rows)},{"summary",std::move(summary)},
               {"source_v_rms",c.voltage},{"source_ohm",c.rs},{"radiation",!p.external.empty()?"imported":p.waveguide?"axisymmetric_horn":p.mesh?"bem":"baffled_pistons"}};
    if(p.waveguide) output["horn"]=study.metadata;
    if(p.mesh) {
        output["mesh"]=study.metadata;
        if(study.metadata.at("elements_per_shortest_wavelength").number_value()<6)
            p.warnings.push_back("Fewer than six elements per shortest wavelength. Refine the mesh.");
    }
    if(!p.probes.empty()) output["probes"]=p.probes;
    else {
        output["angles_deg"]=p.angles;
        output["distance_m"]=p.distance;
    }
    if(!p.points.empty()) output["points_mm"]=input["design"]["points_mm"];
    if(!search.is_null()) output["search"]=std::move(search);
    output["warnings"]=p.warnings;
    return output;
}
}
