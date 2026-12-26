#include "study.hpp"
#include "acusim/physics.hpp"
#include "acusim/pistons.hpp"
#include <numbers>
#include <stdexcept>

namespace acusim {
const char* Project::radiation_name() const {
    if(!external.empty()) return "imported";
    if(spatial) return "horn3d";
    if(waveguide) return "axisymmetric_horn";
    if(mesh) return "bem";
    return mutual?"coupled_pistons":"baffled_pistons";
}

// Keep preflight and all the workflows on the same geometry report.
// The longest-edge screen is a resolution heuristic, not an error bound.
namespace {
void mesh_resolution(Project& p,double edge) {
    double limit=p.model.air.c/(6*edge);
    p.geometry["max_edge_m"]=edge;
    p.geometry["elements_per_shortest_wavelength"]=p.model.air.c/(edge*p.hz.back());
    p.geometry["six_elements_hz"]=limit;
    if(p.hz.back()>limit)
        p.warnings.push_back("Fewer than six elements per shortest wavelength. Refine the mesh.");
}
}
void Project::describe(const bem::Basis& g) {
    Obj patch;
    for(size_t i=0;i<outlets.size();++i) patch[outlets[i]]=g.area[i]*10000;
    size_t faces=mesh->faces.size();
    geometry={{"patch_cm2",patch},{"faces",int(faces)}};
    mesh_resolution(*this,g.max_edge);
    workspace_bytes=sizeof(Complex)*faces*(faces+4*outlets.size())+faces*512;
}
void Project::describe(const horn::Geometry& g) {
    int m=waveguide->modes;
    external_litres=g.volume*1000;
    horn_area=g.throat_area;
    geometry={{"modes",m},{"elements",g.elements},{"volume_l",external_litres},
              {"throat_area_cm2",horn_area*1e4},{"mouth_area_cm2",g.mouth_area*1e4},
              {"elements_per_shortest_wavelength",model.air.c/(g.max_step*hz.back())}};
    workspace_bytes=sizeof(Complex)*size_t(2*g.elements+1)*m*(9*m-2);
}
void Project::describe(const horn3d::Info& g) {
    external_litres=g.volume*1000;
    horn_area=g.throat_area;
    geometry={{"mount",spatial->baffled?"baffle":"free"},{"faces",g.faces},
              {"unknowns",g.unknowns},{"reflections",g.reflections},{"volume_l",external_litres},
              {"throat_area_cm2",horn_area*1e4}};
    if(g.mouth_area) geometry["mouth_area_cm2"]=g.mouth_area*1e4;
    mesh_resolution(*this,g.max_edge);
    workspace_bytes=sizeof(Complex)*g.unknowns*(g.unknowns+1)+size_t(g.faces)*640;
}
void Project::add_geometry(Obj& result) const {
    if(!geometry.empty()) result[mesh?"mesh":"horn"]=geometry;
}

// Compile radiation once per geometry and frequency. Every consuming
// workflow uses the same load matrix and volume-flow transfer functions.
void Study::prepare_radiation() {
    using std::numbers::pi;
    if(!p.external.empty()) return;
    generated.resize(p.hz.size());
    auto& m=p.model;
    const auto n=m.outlets.size();
    std::vector<bem::Vec3> dirs;
    for(auto [az,el]:p.angles) {
        az*=pi/180; el*=pi/180;
        dirs.push_back({std::sin(az)*std::cos(el),std::sin(el),std::cos(az)*std::cos(el)});
    }
    if(n*p.angles.size()*p.hz.size()+((p.mesh || p.mutual)?n*n*p.hz.size():0)>8000000)
        throw std::invalid_argument("radiation cache too large, split this sweep");
    std::vector<double> cosines;
    if(p.waveguide) for(auto d:dirs) cosines.push_back(d[2]);
    // Bound the combined working set of simultaneous factorizations.
    int workers=p.threads;
    if(p.workspace_bytes)
        workers=std::min(workers,std::max(1,int((384u<<20)/p.workspace_bytes)));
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
        } else {
            if(p.mutual) r.load=pistons::loading(m.outlets,f,m.air);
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
}
