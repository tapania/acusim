#include "project.hpp"
#include "acusim/network.hpp"
#include "acusim/pistons.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <set>

namespace acusim {
namespace {
void require(bool ok,const string& msg) { if(!ok) throw std::invalid_argument(msg); }
double get(const J& j,const string& k,double fallback=0) {
    return j[k].is_null()?fallback:j[k].number_value();
}
int index(const std::vector<string>& ids,const string& id) {
    auto it=std::find(ids.begin(),ids.end(),id);
    require(it!=ids.end(),"unknown component or node '"+id+"'");
    return int(it-ids.begin());
}
bem::Vec3 mm(const J& a) { return {a[0].number_value()*.001,a[1].number_value()*.001,a[2].number_value()*.001}; }

void surface(Project& p,const J& b) {
    if (b.is_null()) return;
    if (!b["box_mm"].is_null()) {
        require(b["vertices_mm"].is_null() && b["triangles"].is_null() && b["sources"].is_null() &&
                p.outlets.size()==1,"bem.box_mm requires one outlet and no custom mesh");
        p.mesh=bem::box(mm(b["box_mm"]),int(get(b,"divisions",4)));
    } else {
        require(b["divisions"].is_null() && !b["vertices_mm"].is_null() && !b["triangles"].is_null() &&
                b["sources"].array_items().size()==p.outlets.size(),
                "custom bem needs vertices_mm, triangles and one source per outlet");
        std::vector<int> order;
        for(auto& id:b["sources"].array_items()) order.push_back(index(p.outlets,id.string_value()));
        require(std::set<int>(order.begin(),order.end()).size()==order.size(),"duplicate bem source");
        p.mesh.emplace();
        for(auto& v:b["vertices_mm"].array_items()) p.mesh->vertices.push_back(mm(v));
        std::set<int> seen;
        for(auto& t:b["triangles"].array_items()) {
            int s=t[3].int_value();
            require(s<int(order.size()),"bem source index out of range");
            if(s>=0) seen.insert(s);
            for(int i=0;i<3;i++) require(t[i].int_value()>=0 && t[i].int_value()<int(p.mesh->vertices.size()),
                                       "bem vertex index out of range");
            p.mesh->faces.push_back({{t[0].int_value(),t[1].int_value(),t[2].int_value()},s<0?-1:order[s]});
        }
        require(seen.size()==order.size(),"bem missing source faces");
    }
    auto info=bem::inspect(*p.mesh);
    p.describe(info);
    for(size_t i=0;i<info.area.size();++i)
        if(std::abs(info.area[i]/p.model.outlets[i].area-1)>0.01)
            p.warnings.push_back("Patch "+p.outlets[i]+" differs from its outlet area by >1%. Check volume-flow transformation.");
    for(auto& o:p.model.outlets) require(o.x==0 && o.y==0 && o.z==0,"mesh sets source locations, remove outlet xyz_mm");
    p.warnings.push_back("Experimental exterior BEM. Mesh patches replace piston areas and positions for radiation. Check mesh convergence and irregular frequencies.");
}

// Reduce a sampled linear acoustic plant to its network terminals and
// observation transfers. Rows and columns follow the supplied source order.
void boundary(Project& p,const J& j) {
    auto& b=j["boundary"];
    if(b.is_null()) return;
    for(auto key:{"bem","sweep","angles_deg","distance_m","points_mm"})
        require(j[key].is_null(),string("boundary replaces ")+key);
    auto n=p.outlets.size();
    std::vector<int> order;
    for(auto& id:b["sources"].array_items()) order.push_back(index(p.outlets,id.string_value()));
    require(order.size()==n && std::set<int>(order.begin(),order.end()).size()==n,
            "boundary.sources must list every outlet exactly once");
    for(auto& o:p.model.outlets) require(o.x==0 && o.y==0 && o.z==0,"boundary sets outlet positions");
    for(auto& probe:b["probes"].array_items()) {
        auto& label=probe.string_value();
        require(label.find_first_not_of("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_-")==string::npos,
                "boundary.probes must be simple IDs");
        p.probes.push_back(label);
    }
    size_t m=p.probes.size(),count=b["samples"].array_items().size();
    require(std::set<string>(p.probes.begin(),p.probes.end()).size()==m,"duplicate boundary probe");
    require(n*(n+m)*count<=8000000,"split large boundary data");
    require(j["hz"].array_items().size()==count,"need explicit hz matching boundary.samples");
    p.external_litres=get(b,"volume_l");
    auto as_complex=[](const J& v){return Complex(v[0].number_value(),v[1].number_value());};
    for(size_t k=0;k<count;++k) {
        auto& sample=b["samples"][k];
        require(sample["hz"]==j["hz"][k],"boundary Hz mismatch at "+std::to_string(k));
        require(sample["z"].array_items().size()==n*n && sample["h"].array_items().size()==n*m,
                "wrong boundary matrix dimensions at "+std::to_string(k));
        Radiation r;
        r.load.resize(n*n); r.field.resize(n*m);
        for(size_t col=0;col<n;++col) {
            for(size_t row=0;row<n;++row)
                r.load[order[row]*n+order[col]]=as_complex(sample["z"][row*n+col]);
            for(size_t row=0;row<m;++row)
                r.field[row*n+order[col]]=as_complex(sample["h"][row*n+col]);
        }
        p.external.push_back(std::move(r));
    }
    p.warnings.push_back("Imported loads and probes. Regenerate for any change to the represented acoustics.");
}

void frequencies(Project& p,const J& j) {
    auto& sw=j["sweep"];
    if(!j["hz"].is_null()) {
        require(sw.is_null(),"choose hz or sweep");
        for(auto& x:j["hz"].array_items()) {
            require(p.hz.empty() || x.number_value()>p.hz.back(),"hz must increase strictly");
            p.hz.push_back(x.number_value());
        }
    } else {
        double a=get(sw,"start_hz",20),b=get(sw,"stop_hz",500);
        int n=int(get(sw,"points",121));
        require(a<b,"sweep.stop_hz must exceed start_hz");
        for(int i=0;i<n;++i) p.hz.push_back(a*std::pow(b/a,double(i)/(n-1)));
        p.hz.back()=b;
    }
    for(auto& pair:j["angles_deg"].array_items()) {
        require(std::abs(pair[1].number_value())<=90,"elevation must be in [-90,90]");
        p.angles.push_back({pair[0].number_value(),pair[1].number_value()});
    }
    if(!j["points_mm"].is_null()) {
        require(j["distance_m"].is_null() && j["angles_deg"].is_null(),
                "points_mm replaces distance_m and angles_deg");
        for(auto& coord:j["points_mm"].array_items()) {
            p.probes.push_back("p"+std::to_string(p.points.size()));
            p.points.push_back(mm(coord));
        }
    }
    if(!p.probes.empty()) p.angles.resize(p.probes.size());
    if(p.angles.empty()) p.angles.push_back({0,0});
    require(p.hz.size()*(p.angles.size()+p.nodes.size()+p.drivers.size()+p.ducts.size()+p.outlets.size())<=500000,
            "sweep too large, split into smaller jobs");
    p.threads=int(get(j,"threads",1));
    p.distance=get(j,"distance_m",1);
    auto& goal=j["goal"];
    p.band_end=p.hz.size();
    if(!goal["band_hz"].is_null()) {
        auto& b=goal["band_hz"];
        p.band_begin=std::lower_bound(p.hz.begin(),p.hz.end(),b[0].number_value())-p.hz.begin();
        p.band_end=std::upper_bound(p.hz.begin(),p.hz.end(),b[1].number_value())-p.hz.begin();
        require(p.band_begin<p.band_end,"goal.band_hz must include at least one sample");
    }
    p.budget=int(get(goal,"budget",128));
    p.seed=int(get(goal,"seed",0));
    p.excursion=get(goal,"max_peak_mm");
    p.speed=get(goal,"max_duct_m_s");
    p.power=get(goal,"max_w");
    p.litres=get(goal,"max_litres");
    for(auto& off:goal["angle_offsets_db"].array_items()) p.offsets.push_back(off.number_value());
    if(p.offsets.empty()) p.offsets.push_back(0);
    require(p.offsets.size()<=p.angles.size(),"more angle targets than probes");
    auto& curve=goal["curve"].array_items();
    require(curve.empty() || goal["target_db"].is_null(),"choose curve or target_db");
    double prev=0;
    for(auto& pt:curve) {
        require(pt[0].number_value()>prev && std::abs(pt[1].number_value())<=300,
                "curve needs increasing positive Hz and dB within +/-300");
        prev=pt[0].number_value();
    }
    size_t i=0;
    for(double f:p.hz) {
        if(curve.empty()) p.target.push_back(get(goal,"target_db",85));
        else {
            while(i+2<curve.size() && f>curve[i+1][0].number_value()) ++i;
            double a=curve[i][0].number_value(),b=curve[i+1][0].number_value();
            double t=std::clamp(std::log(f/a)/std::log(b/a),0.,1.);
            p.target.push_back(std::lerp(curve[i][1].number_value(),curve[i+1][1].number_value(),t));
        }
    }
}

void variables(Project& p,const J& input,bool variations) {
    for(auto& [path,bounds]:input["goal"]["vary"].object_items()) {
        double lo=bounds[0].number_value(),hi=bounds[1].number_value();
        auto a=path.find('.'), b=path.find('.',a+1);
        string group=path.substr(0,a), id=path.substr(a+1,b-a-1), key=path.substr(b+1);
        auto& v=b==string::npos?input[group][id]:input[group][id][key];
        require(a!=string::npos && v.is_number(),"vary requires existing numeric field: "+path);
        Knob k{path,v.number_value(),lo,hi,{}};
        require(lo<hi && lo<=k.initial && k.initial<=hi,"range must contain initial value: "+path);
        if(group=="nodes" && b==string::npos) {
            int i=index(p.nodes,id);
            k.apply=[i](Model& m,double x){m.nodes[i].volume=x*.001;};
        } else if(group=="ducts") {
            int i=index(p.ducts,id);
            if(key=="length_mm") k.apply=[i](Model& m,double x){m.ducts[i].length=x*.001;};
            if(key=="sheet_Pa_s_m") k.apply=[i](Model& m,double x){m.ducts[i].sheet=x;};
            if(key=="gap_mm" && lo>=.001) k.apply=[i](Model& m,double x){m.ducts[i].gap=.001*x;};
            if(key=="loss_Np_m") k.apply=[i](Model& m,double x){m.ducts[i].loss=x;};
            if(key=="area_cm2") k.apply=[i](Model& m,double x){
                auto& d=m.ducts[i]; d.area=x*.0001; if(d.shape==Shape::cylinder)d.end_area=d.area;};
            if(key=="end_cm2") k.apply=[i](Model& m,double x){m.ducts[i].end_area=x*.0001;};
        } else if(group=="drivers") {
            int i=index(p.drivers,id);
            if(variations && key=="bl_Tm" && lo>0) k.apply=[i](Model& m,double x){m.drivers[i].bl=x;};
            if(variations && key=="re_ohm") k.apply=[i](Model& m,double x){m.drivers[i].re=x;};
            if(variations && key=="le_mH") k.apply=[i](Model& m,double x){m.drivers[i].le=.001*x;};
            if(key=="mmd_g") k.apply=[i](Model& m,double x){m.drivers[i].mass=x*.001;};
            if(key=="cms_mm_N") k.apply=[i](Model& m,double x){m.drivers[i].compliance=x*.001;};
            if(key=="rms_Ns_m") k.apply=[i](Model& m,double x){m.drivers[i].damping=x;};
            if(key=="volts") k.apply=[i](Model& m,double x){m.drivers[i].drive.volts=x;};
            if(key=="delay_ms") k.apply=[i](Model& m,double x){m.drivers[i].drive.delay=x*.001;};
            if(key=="cutoff_hz") k.apply=[i](Model& m,double x){m.drivers[i].drive.cutoff=x;};
        }
        require(bool(k.apply),"unsupported vary path "+path);
        p.knobs.push_back(k);
    }
    if(!p.knobs.empty()) {
        for(bool upper:{false,true}) {
            std::vector<double> x;
            Model m=p.model;
            for(auto& k:p.knobs) {
                x.push_back(upper?k.high:k.low);
                k.apply(m,x.back());
            }
            validate_structure(tuned(input,p.knobs,x));
            Network check(m);
        }
    }
}
}
J tuned(const J& input,const std::vector<Knob>& knobs,const std::vector<double>& values) {
    Obj root=input.object_items();
    for(size_t i=0;i<knobs.size();++i) {
        auto& path=knobs[i].path;
        auto a=path.find('.'), b=path.find('.',a+1);
        string group=path.substr(0,a), id=path.substr(a+1,b-a-1);
        Obj parts=root[group].object_items();
        if(b==string::npos) parts[id]=values.at(i);
        else {
            Obj part=parts[id].object_items();
            part[path.substr(b+1)]=values.at(i);
            parts[id]=std::move(part);
        }
        root[group]=std::move(parts);
    }
    return root;
}

Project compile(const J& j,bool variations) {
    validate_structure(j);
    Project p;
    auto& m=p.model;
    m.air={get(j["air"],"rho",1.204),get(j["air"],"c",343)};
    for(auto& [id,v]:j["nodes"].object_items()) {
        p.nodes.push_back(id);
        m.nodes.push_back({.001*v.number_value(),get(j["leaks"],id)});
    }
    for(auto& [id,v]:j["leaks"].object_items()) index(p.nodes,id);
    auto node=[&](const J& o,const string& k){return index(p.nodes,o[k].string_value());};
    bool active=false;
    for(auto& [id,d]:j["drivers"].object_items()) {
        Driver x;
        x.front=node(d,"front"); x.back=node(d,"back");
        x.area=get(d,"sd_cm2")*.0001; x.mass=get(d,"mmd_g")*.001;
        x.compliance=get(d,"cms_mm_N")*.001; x.damping=get(d,"rms_Ns_m"); x.bl=get(d,"bl_Tm");
        require(d["creep_beta"].is_null()==d["creep_hz"].is_null(),id+": give both creep_beta and creep_hz");
        x.creep_beta=get(d,"creep_beta"); x.creep_hz=get(d,"creep_hz");
        if(x.bl==0) {
            for(auto k:{"re_ohm","le_mH","l2_mH","r2_ohm","ke_ohm_sqrt_s","volts","delay_ms","filter","cutoff_hz","sos","fs_hz","max_v_rms","max_a_rms"})
                require(d[k].is_null(),id+": passive radiator cannot have "+k);
            x.re=1; x.le=0; x.drive.volts=0;
        } else {
            require(!d["re_ohm"].is_null(),id+": active driver requires re_ohm");
            require(d["l2_mH"].is_null()==d["r2_ohm"].is_null(),id+": give both l2_mH and r2_ohm");
            x.l2=.001*get(d,"l2_mH"); x.r2=get(d,"r2_ohm");
            x.ke=get(d,"ke_ohm_sqrt_s");
            require(!x.ke || x.l2>0,id+": ke_ohm_sqrt_s needs l2_mH and r2_ohm");
            x.re=get(d,"re_ohm"); x.le=.001*get(d,"le_mH");
            x.drive={get(d,"volts",2.83),get(d,"delay_ms")*.001,get(d,"cutoff_hz")};
            auto& f=d["filter"].string_value();
            if(f=="lowpass2") x.drive.filter=Filter::lowpass2;
            if(f=="highpass2") x.drive.filter=Filter::highpass2;
            if(f=="lowpass4") x.drive.filter=Filter::lowpass4;
            if(f=="highpass4") x.drive.filter=Filter::highpass4;
            require((x.drive.filter==Filter::none)==(x.drive.cutoff==0),id+": specify cutoff_hz and filter together");
            require(d["sos"].is_null()==d["fs_hz"].is_null(),id+": give both sos and fs_hz");
            x.drive.fs=get(d,"fs_hz");
            for(auto& section:d["sos"].array_items()) {
                std::array<double,6> b;
                for(size_t i=0;i<6;++i) b[i]=section[i].number_value();
                x.drive.sos.push_back(b);
            }
            active=true;
        }
        p.vmax.push_back(get(d,"max_v_rms"));
        p.imax.push_back(get(d,"max_a_rms"));
        p.xmax.push_back(get(d,"xmax_mm"));
        p.drivers.push_back(id); m.drivers.push_back(x);
    }
    require(active,"at least one active driver is required");
    for(auto& [id,d]:j["ducts"].object_items()) {
        auto& s=d["shape"].string_value();
        Shape shape=s=="conical"?Shape::conical:s=="exponential"?Shape::exponential:Shape::cylinder;
        require((shape==Shape::cylinder)==d["end_cm2"].is_null(),id+": specify end_cm2 only for tapered ducts");
        p.ducts.push_back(id);
        double area=get(d,"area_cm2");
        m.ducts.push_back({node(d,"from"),node(d,"to"),get(d,"length_mm")*.001,area*.0001,
                          get(d,"end_cm2",area)*.0001,get(d,"loss_Np_m"),shape,get(d,"gap_mm")*.001,get(d,"sheet_Pa_s_m")});
        for (auto& row:d["loss_curve"].array_items())
            m.ducts.back().loss_curve.push_back({row[0].number_value(),row[1].number_value()});
    }
    for(auto& [id,o]:j["outlets"].object_items()) {
        auto xyz=mm(o["xyz_mm"]);
        m.outlets.push_back({index(p.nodes,id),get(o,"area_cm2")*.0001,xyz[0],xyz[1],xyz[2]});
        p.outlets.push_back(id);
    }
    Network validation(m);
    boundary(p,j);
    frequencies(p,j);
    for(auto& d:m.drivers) if(!d.drive.sos.empty())
        require(p.hz.back()<d.drive.fs/2,"sweep reaches or exceeds Nyquist");
    if(!j["horn"].is_null()) {
        auto& spec=j["horn"];
        require(j["bem"].is_null() && j["boundary"].is_null(),
                "horn provides its own baffled radiation, omit bem and boundary");
        require(m.outlets.size()==1,"horn needs exactly one throat outlet");
        auto& o=m.outlets.front();
        require(!o.x && !o.y && !o.z,"horn sets the origin at its mouth, omit xyz_mm");
        auto& h=p.waveguide.emplace();
        for(auto& row:spec["wall_mm"].array_items())
            h.wall.push_back({row[0].number_value()*.001,row[1].number_value()*.001});
        double k=2*std::numbers::pi*p.hz.back()/m.air.c;
        double ka=k*h.wall.back().radius;
        require(ka<=80,"horn mouth ka must not exceed 80");
        h.modes=int(get(spec,"modes",std::min(28.,std::max(8.,std::ceil(ka*.65)+4))));
        h.elements=int(get(spec,"elements",std::min(512.,std::max(32.,std::ceil(1.6*k*h.wall.back().z)))));
        auto g=horn::inspect(h);
        require(std::abs(o.area/g.throat_area-1)<.001,"horn outlet area must match the throat disk within 0.1%");
        p.describe(g);
        p.warnings.push_back("Lossless axisymmetric horn, uniform piston throat and infinite baffle. Check wall, radial and axial refinement.");
        if(k*g.max_step>.8) p.warnings.push_back("Coarse horn mesh. Increase elements to at least eight per wavelength.");
        double widest=0;
        for(auto t:h.wall) widest=std::max(widest,t.radius);
        if(h.modes<k*widest*.65+3) p.warnings.push_back("Low radial resolution. Increase horn modes and check off-axis convergence.");
        if(k*h.wall.front().radius>3.8317)
            p.warnings.push_back("Axisymmetric higher modes can propagate at the throat. Verify the assumed uniform inlet velocity.");
    }
    if(!j["horn3d"].is_null()) {
        auto& spec=j["horn3d"];
        require(!p.waveguide && j["bem"].is_null() && j["boundary"].is_null(),
                "horn3d replaces horn, bem and boundary");
        require(m.outlets.size()==1,"horn3d needs exactly one throat outlet");
        auto& o=m.outlets[0];
        require(!o.x && !o.y && !o.z,"horn3d sets the throat location, omit xyz_mm");
        auto& g=p.spatial.emplace();
        if(!spec["sections_mm"].is_null()) {
            for(auto name:{"vertices_mm","triangles","volume_l","mount"})
                require(spec[name].is_null(),"horn3d loft uses sections_mm, cells and optional shell_mm");
            std::vector<horn3d::Section> wall;
            for(auto& row:spec["sections_mm"].array_items()) {
                require(row.array_items().size()!=5,"horn3d section needs both centre offsets");
                wall.push_back({row[0].number_value()*.001,row[1].number_value()*.001,
                    row[2].number_value()*.001,row[3].is_null()?2.:row[3].number_value(),
                    row[4].number_value()*.001,row[5].number_value()*.001});
            }
            g=horn3d::loft(wall,int(get(spec,"cells",6)),get(spec,"shell_mm")*.001);
        } else {
            require(!spec["mount"].is_null() && spec["cells"].is_null() && spec["shell_mm"].is_null()
                    && spec["vertices_mm"].is_array() && spec["triangles"].is_array(),
                    "custom horn3d needs mount, vertices_mm and triangles");
            g.baffled=spec["mount"].string_value()=="baffle";

            bool split=false;
            for(auto& t:spec["triangles"].array_items()) split|=t[3].int_value()==2;
            require((g.baffled || split)==spec["volume_l"].is_null(),
                    "only single-domain free custom horns must supply volume_l");
            g.air_volume=get(spec,"volume_l")*.001;
            for(auto& v:spec["vertices_mm"].array_items()) g.mesh.vertices.push_back(mm(v));
            for(auto& t:spec["triangles"].array_items()) {
                require(t[3].int_value()<=2,"invalid horn3d face tag");
                g.mesh.faces.push_back({{t[0].int_value(),t[1].int_value(),t[2].int_value()},t[3].int_value()});
            }
        }
        g.symmetry=get(spec,"symmetry",1)!=0;
        p.trace=get(spec,"trace")!=0;
        auto info=horn3d::inspect(g);
        require(!p.trace || p.hz.size()*info.faces<=500000,"split horn3d surface trace into shorter sweeps");
        require(std::abs(o.area/info.throat_area-1)<.05,"match outlet to the horn3d throat within 5% or refine the mesh");
        p.describe(info);
        if(std::abs(o.area/info.throat_area-1)>.01)
            p.warnings.push_back("Throat triangulation differs from the outlet area by over 1%. Check refinement.");
        p.warnings.push_back("Rigid 3D horn with reconstructed surface pressure. Check polar power balance and mesh convergence.");
        if(!g.baffled) p.warnings.push_back("Free-space BEM may have irregular frequencies. Check isolated peaks on another mesh.");
    }
    surface(p,j["bem"]);
    if(!j["piston_coupling"].is_null()) {
        require(!p.mesh && !p.waveguide && !p.spatial && p.external.empty(),
                "piston_coupling applies only to baffled pistons");
        p.mutual=j["piston_coupling"].string_value()=="mutual";
        if(p.mutual) pistons::validate(m.outlets,p.hz.back(),m.air);
    }
    if(!p.points.empty()) {
        if(p.mesh) bem::validate_exterior(*p.mesh,p.points);
        else if(p.spatial) horn3d::validate_points(*p.spatial,p.points);
        else if(p.waveguide) {
            for(auto& pt:p.points)
                require(pt[2]>0 || (pt[2]==0 && std::hypot(pt[0],pt[1])>p.waveguide->wall.back().radius),
                        "horn points need z > 0, or z = 0 outside the mouth");
        } else for(auto& pt:p.points) for(auto& o:m.outlets)
            require(pt[2]>o.z,"piston points_mm must be in front of every baffle plane");
    }
    variables(p,j,variations);
    if(p.baffled()) {
        for(auto angle:p.angles) if(std::abs(angle[0])>90 && std::abs(angle[1])<90) {
            p.warnings.push_back("Behind an infinite baffle pressure is zero. Use bem for a rear response.");
            break;
        }
    }
    // A closed junction behind a single piston imposes zero flow.
    for(size_t i=0;i<m.nodes.size();++i) {
        if(m.nodes[i].volume>0 || m.nodes[i].leakage>0) continue;
        int endpoints=0;
        for(auto& d:m.drivers) endpoints+=d.front==int(i) || d.back==int(i);
        for(auto& d:m.ducts) if(d.from==int(i) || d.to==int(i)) endpoints+=2;
        for(auto& o:m.outlets) if(o.node==int(i)) endpoints+=2;
        if(endpoints==1) p.warnings.push_back("Junction "+p.nodes[i]+" blocks its only piston. Check volume or add an outlet.");
    }
    if(!p.mesh && p.external.empty() && m.outlets.size()>1)
        p.warnings.push_back("Piston outlets sum coherently but neglect mutual loading. Use bem for a coupled exterior.");
    for(size_t i=0;i<m.ducts.size();++i) {
        auto& d=m.ducts[i];
        if(2*p.hz.back()*std::sqrt(std::numbers::pi*std::max(d.area,d.end_area))/m.air.c>=1.841)
            p.warnings.push_back("Duct "+p.ducts[i]+" reaches the first circular higher mode. Check plane-wave validity.");
    }
    return p;
}
}
