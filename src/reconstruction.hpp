#pragma once
#include "panels.hpp"

namespace acusim::bem::detail {
// Piecewise linear pressure, indexed by the same centroid unknowns. Each
// tangent gradient is a least-squares fit to face differences. Never
// extrapolate across a sharp edge or through a shared aperture seam.
struct Stencil {
    struct Term { int face; double u,v; };
    Vec3 u,v;
    std::array<Term,4> terms{}; // at most three edge neighbours plus self
    int count=0;
    std::array<double,6> du{},dv{};
    template<class F> void scatter(C x,C y,F add) const {
        for(int i=0;i<count;++i) {
            auto t=terms[i];
            add(t.face,x*t.u+y*t.v);
        }
    }
    template<class F> std::array<C,2> gradient(F get) const {
        C a{},b{};
        for(int i=0;i<count;++i) {
            auto t=terms[i];
            auto p=get(t.face);
            a+=p*t.u;
            b+=p*t.v;
        }
        return {a,b};
    }
};

inline std::vector<Stencil> stencils(const Mesh& mesh,const std::vector<Panel>& p, bool split=false) {
    std::vector<Stencil> out(p.size());
    std::map<Index,int> edges;
    // At a split lip three sheets meet. They have separate tangent spaces.
    auto region=[&](int i){return split ? std::max(0,p[i].source) : 0;};
    for(int i=0;i<int(p.size());++i) {
        auto f=mesh.faces[i].vertices;
        for(int j=0;j<3;++j) edges[{region(i),f[j],f[(j+1)%3]}]=i;
    }
    for(int i=0;i<int(p.size());++i) {
        auto& s=out[i];
        auto& t=p[i];
        s.u=t.vertex[1]-t.vertex[0];
        s.u=s.u*(1./length(s.u));
        s.v=cross(t.normal,s.u);
        for(int q=0;q<6;++q) {
            Vec3 offset=t.quad[q]-t.center;
            s.du[q]=dot(offset,s.u);
            s.dv[q]=dot(offset,s.v);
        }
        auto f=mesh.faces[i].vertices;
        double xx=0,xy=0,yy=0;
        for(int j=0;j<3;++j) {
            auto it=edges.find({region(i),f[(j+1)%3],f[j]});
            if(it==edges.end()) continue;
            int k=it->second;
            if(dot(t.normal,p[k].normal)<.7) continue;
            Vec3 d=p[k].center-t.center;
            double x=dot(d,s.u),y=dot(d,s.v);
            xx+=x*x;xy+=x*y;yy+=y*y;
            s.terms[s.count++]={k,x,y};
        }
        double det=xx*yy-xy*xy;
        // Fall back to the constant basis on an ill-conditioned patch.
        if(det<=1.e-6*(xx+yy)*(xx+yy)) {s.count=0;continue;}
        double sx=0,sy=0;
        for(int k=0;k<s.count;++k) {
            auto& q=s.terms[k];
            double x=(yy*q.u-xy*q.v)/det,y=(xx*q.v-xy*q.u)/det;
            q.u=x; q.v=y;
            sx+=x; sy+=y;
        }
        s.terms[s.count++]={i,-sx,-sy};
    }
    return out;
}

using Gradient = std::array<C,2>;
// Integrate static kernels analytically for near triangles. The double layer
// is a signed solid angle. Planar divergence reduces the single layer to
// edge integrals minus height times solid angle, finite even on the diagonal.
struct Layers { C single{}, dual{}, u{}, v{}; };
inline Layers kernels(Vec3 x, const Panel& p, double k, const Stencil& basis, bool self, bool rigid=false) {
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
        if (need_v || angle) {
            // For a linear basis the first tangential moment of the
            // static double layer follows from integration by parts.
            // (y-x)_t h/R^3 = -h grad_t(1/R). The same edge logs
            // also give the constant single layer.
            Vec3 moment=delta*angle;
            auto edge=[&](Vec3 u,Vec3 v,double sum) {
                double d=length(v-u);
                Vec3 normal=cross(v-u,p.normal)*(1./d);
                double l=sum>d?std::log1p(2*d/(sum-d)):0.;
                moment=moment-normal*(height*l);
                return dot(u,normal)*l;
            };
            double sum=edge(a,b,ra+rb);
            sum+=edge(b,c,rb+rc);
            sum+=edge(c,a,rc+ra);
            if(need_v) m.single=sum-height*angle;
            m.u=dot(moment,basis.u);
            m.v=dot(moment,basis.v);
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
        if (!self) {
            C dual=C((co-sub)+kr*si,kr*co-si)*(height*scale/(r*r));
            m.dual+=dual;
            m.u+=basis.du[t]*dual;
            m.v+=basis.dv[t]*dual;
        }
    }
    return m;
}

// Far limit of the same two layers, omitting exp(-ikr)/(4 pi r).
inline Layers far_layers(Vec3 dir,const Panel& p,double k,const Stencil& basis) {
    C ikn=j*(k*dot(dir,p.normal));
    Layers h;
    for(int q=0;q<6;++q) {
        C g=std::exp(j*(k*dot(dir,p.quad[q])))*(q<3?w0:w1);
        h.single+=g;
        h.u+=g*basis.du[q];
        h.v+=g*basis.dv[q];
    }
    h.single*=p.area;
    h.dual=h.single*ikn;
    h.u*=ikn*p.area;
    h.v*=ikn*p.area;
    return h;
}

inline C pressure_term(const Layers& h,C value,Gradient slope) {
    return h.dual*value+h.u*slope[0]+h.v*slope[1];
}
}
