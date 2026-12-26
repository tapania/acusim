#pragma once
#include "acusim/bem.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <numbers>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace acusim::bem::detail {
using C = std::complex<double>;
using Index = std::array<int,3>;
constexpr double pi = std::numbers::pi;
constexpr C j(0,1);

inline void require(bool ok, const char* message) {
    if (!ok) throw std::invalid_argument(message);
}
inline bool positive(double x) { return x>0 && std::isfinite(x); }
inline Vec3 operator+(Vec3 a, Vec3 b) { return {a[0]+b[0], a[1]+b[1], a[2]+b[2]}; }
inline Vec3 operator-(Vec3 a, Vec3 b) { return {a[0]-b[0], a[1]-b[1], a[2]-b[2]}; }
inline Vec3 operator*(Vec3 a, double s) { return {a[0]*s,a[1]*s,a[2]*s}; }
inline double dot(Vec3 a, Vec3 b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
inline Vec3 cross(Vec3 a, Vec3 b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
inline double length(Vec3 v) { return std::sqrt(dot(v,v)); }
struct Panel {
    std::array<Vec3,3> vertex;
    Vec3 center, normal;
    double area, edge;
    int source;
    std::array<Vec3,6> quad;
};

// Degree-four, six-point symmetric rule. Constant basis and centroid testing.
constexpr double w0 = .223381589678011, w1 = .109951743655322;
inline std::vector<Panel> panels(const Mesh& mesh, Basis& out, size_t limit=2048) {
    const auto& v=mesh.vertices;
    require(mesh.faces.size()>=4 && mesh.faces.size()<=limit, "BEM triangle count out of range");
    std::vector<Panel> result;
    result.reserve(mesh.faces.size());
    std::vector<int> component(mesh.faces.size());
    std::iota(component.begin(),component.end(),0);
    auto root=[&](int i) {
        while (component[i]!=i) i=component[i];
        return i;
    };
    std::map<std::pair<int,int>,int> edges;
    for (const auto& face : mesh.faces) {
        int i=static_cast<int>(result.size());
        const auto& f=face.vertices;
        for (int id : f)
            require(id>=0 && static_cast<size_t>(id)<v.size(), "BEM vertex index out of bounds");
        require(face.source>=-1 && face.source<64, "BEM source must be -1 or 0..63");
        out.sources=std::max(out.sources,1+face.source);
        auto a=v[f[0]], b=v[f[1]], c=v[f[2]], n=cross(b-a,c-a);
        double twice=length(n), h=std::max({length(b-a),length(c-b),length(a-c)});
        require(positive(twice) && positive(h) && twice>1e-10*h*h, "degenerate BEM triangle");
        out.max_edge=std::max(out.max_edge,h);
        Panel p{{a,b,c}, a+((b-a)+(c-a))*(1./3.), n*(1./twice), .5*twice,h,face.source,{}};
        for (int t=0;t<3;++t) {
            const int r=f[t], s=f[(t+1)%3];
            require(edges.emplace(std::make_pair(r,s),i).second,"BEM duplicate directed edge or reversed triangle");
            auto other=edges.find({s,r});
            if (other!=edges.end()) component[root(i)]=root(other->second);
            Vec3 delta=v[r]-p.center;
            p.quad[t]=p.center+delta*(1.-3.*.445948490915965);
            p.quad[t+3]=p.center+delta*(1.-3.*.091576213509771);
        }
        result.push_back(p);
    }
    for (const auto& edge : edges)
        require(edges.count({edge.first.second,edge.first.first})!=0,"BEM mesh must be closed");
    require(out.sources>0,"BEM requires a radiating patch");
    out.area.assign(out.sources,0.);
    std::vector<double> volume(mesh.faces.size());
    for (int i=0;i<static_cast<int>(result.size());++i) {
        const auto& p=result[i];
        int r=root(i);
        volume[r]+=dot(p.vertex[0]-result[r].vertex[0],p.normal)*p.area/3.;
        if (p.source>=0) out.area[p.source]+=p.area;
    }
    for (int i=0;i<static_cast<int>(result.size());++i)
        if (root(i)==i) require(positive(volume[i]),"BEM component must enclose positive volume with outward normals");
    for (double a : out.area) require(positive(a),"BEM patch indices must start at zero and have no gaps");
    return result;
}

// Integrate static kernels analytically for near triangles. The double layer
// is a signed solid angle. Planar divergence reduces the single layer to
// edge integrals minus height times solid angle, finite even on the diagonal.
struct Layers { C single{}, dual{}; };
inline Layers kernels(Vec3 x, const Panel& p, double k, bool self, bool rigid=false) {
    Layers m;
    const Vec3 delta=x-p.center;
    const double height=self ? 0. : dot(delta,p.normal);
    const bool near=dot(delta,delta)<4*p.edge*p.edge;
    const bool need_v=p.source>=0 && !rigid;
    if (near) {
        const Vec3 a=p.vertex[0]-x, b=p.vertex[1]-x, c=p.vertex[2]-x;
        const double ra=length(a), rb=length(b), rc=length(c);
        const double angle=std::abs(height)<1e-14*p.edge ? 0. :
            2*std::atan2(2*p.area*height,ra*rb*rc+dot(a,b)*rc+dot(b,c)*ra+dot(c,a)*rb);
        m.dual=angle;
        if (need_v) {
            auto edge=[&](Vec3 u,Vec3 v,double sum) {
                double d=length(v-u);
                double offset=dot(u,cross(v-u,p.normal))/d;
                return sum>d ? offset*std::log1p(2*d/(sum-d)) : 0.;
            };
            m.single=edge(a,b,ra+rb)+edge(b,c,rb+rc)+edge(c,a,rc+ra)-height*angle;
        }
    }
    if (height==0 && !need_v) return m;
    const double sub=near ? 1. : 0.;
    for (int t=0;t<6;++t) {
        double r=length(x-p.quad[t]);
        if (!(r>0)) throw std::runtime_error("BEM coincident quadrature and test points");
        double kr=k*r;
        double co=std::cos(kr), si=std::sin(kr);
        double scale=p.area*(t<3 ? w0 : w1)/r;
        if (need_v) m.single+=C(co-sub,-si)*scale;
        if (!self) m.dual+=C((co-sub)+kr*si,kr*co-si)*(height*scale/(r*r));
    }
    return m;
}

// Fused elimination on [H | b0 ... bN]. Retain no separate G or inverse.
// Expanding the complex row update exposes contiguous arithmetic to SIMD
// without changing floating-point flags for the rest of the solver.
inline void eliminate(std::vector<C>& a, int n, int sources) {
    int width=n+sources;
    auto row=[&](int i) { return a.data()+i*width; };
    for (int t=0;t<n;++t) {
        int pivot=t;
        for (int i=t+1;i<n;++i)
            if (std::norm(row(i)[t])>std::norm(row(pivot)[t])) pivot=i;
        C* top=row(t);
        if (pivot!=t) std::swap_ranges(top+t,top+width,row(pivot)+t);
        if (!(std::norm(top[t])>1e-24))
            throw std::runtime_error("ill-conditioned BEM pivot, change frequency or mesh");
        C inv=1./top[t];
        for (int col=t+1;col<width;++col) top[col]*=inv;
        for (int i=t+1;i<n;++i) {
            C* target=row(i);
            double re=target[t].real(), im=target[t].imag();
            if (re==0 && im==0) continue;
            for (int col=t+1;col<width;++col) {
                double u=top[col].real(), v=top[col].imag();
                target[col]-=C(re*u-im*v,re*v+im*u);
            }
        }
    }
    for (int t=n-1;t>=0;--t)
        for (int i=t+1;i<n;++i)
            for (int s=n;s<width;++s) row(t)[s]-=row(t)[i]*row(i)[s];
}
}
