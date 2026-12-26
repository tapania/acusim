#include "acusim/bem.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <numbers>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace acusim::bem {
namespace {
using C = std::complex<double>;
using Index = std::array<int,3>;
constexpr double pi = std::numbers::pi;
constexpr C j(0,1);

void require(bool ok, const char* message) {
    if (!ok) throw std::invalid_argument(message);
}
bool positive(double x) { return x>0 && std::isfinite(x); }
Vec3 operator+(Vec3 a, Vec3 b) { return {a[0]+b[0], a[1]+b[1], a[2]+b[2]}; }
Vec3 operator-(Vec3 a, Vec3 b) { return {a[0]-b[0], a[1]-b[1], a[2]-b[2]}; }
Vec3 operator*(Vec3 a, double s) { return {a[0]*s,a[1]*s,a[2]*s}; }
double dot(Vec3 a, Vec3 b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
Vec3 cross(Vec3 a, Vec3 b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
double length(Vec3 v) { return std::sqrt(dot(v,v)); }
struct Panel {
    std::array<Vec3,3> vertex;
    Vec3 center, normal;
    double area, edge;
    int source;
    std::array<Vec3,6> quad;
};

// Degree-four, six-point symmetric rule. Constant basis and centroid testing.
constexpr double w0 = .223381589678011, w1 = .109951743655322;
std::vector<Panel> panels(const Mesh& mesh, Basis& out) {
    const auto& v=mesh.vertices;
    require(mesh.faces.size()>=4 && mesh.faces.size()<=2048, "BEM requires 4..2048 triangles");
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
Layers kernels(Vec3 x, const Panel& p, double k, bool self) {
    Layers m;
    const Vec3 delta=x-p.center;
    const double height=self ? 0. : dot(delta,p.normal);
    const bool near=dot(delta,delta)<4*p.edge*p.edge;
    const bool need_v=p.source>=0;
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
void eliminate(std::vector<C>& a, int n, int sources) {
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
// For a 180-degree rotation around z, pair the triangles using exact
// coordinates. Either every patch maps to a whole patch, or we decline
// the optimization. Returning identity order selects the dense fallback.
struct Ordering {
    std::vector<int> face, mirror;
    bool odd=false;
};
Ordering order(const Mesh& mesh,int s) {
    int n=static_cast<int>(mesh.faces.size());
    Ordering dense;
    dense.face.resize(n);
    std::iota(dense.face.begin(),dense.face.end(),0);
    if (n%2) return dense;
    std::map<Vec3,int> vertices;
    std::map<Index,int> faces;
    for (int i=0;i<n;++i) {
        Index v=mesh.faces[i].vertices;
        for (int id : v) {
            auto [it,inserted]=vertices.emplace(mesh.vertices[id],id);
            if (!inserted && it->second!=id) return dense;
        }
        std::sort(v.begin(),v.end());
        if (!faces.emplace(v,i).second) return dense;
    }
    Ordering o;
    o.face.resize(n);
    o.mirror.assign(s,-1);
    int pairs=0;
    for (int i=0;i<n;++i) {
        Index v=mesh.faces[i].vertices;
        for (int& id : v) {
            auto x=mesh.vertices[id];
            auto it=vertices.find({-x[0],-x[1],x[2]});
            if (it==vertices.end()) return dense;
            id=it->second;
        }
        std::sort(v.begin(),v.end());
        auto it=faces.find(v);
        if (it==faces.end() || it->second==i) return dense;
        int other=it->second;
        int a=mesh.faces[i].source,b=mesh.faces[other].source;
        if ((a<0)!=(b<0)) return dense;
        if (a>=0) {
            if (o.mirror[a]!=-1 && o.mirror[a]!=b) return dense;
            o.mirror[a]=b;
            if (a!=b) o.odd=true;
        }
        if (other>i) {
            o.face[pairs]=i;
            o.face[pairs+n/2]=other;
            ++pairs;
        }
    }
    return o;
}

// If panels can be paired, the matrix has blocks [A B; B A] and the
// right hand sides [X; X P], where P permutes the sources. Solve on
// even and odd subspaces. No odd system exists for invariant patches.
std::vector<C> surface(const std::vector<Panel>& p,const Ordering& o,int s,double k,C force) {
    const bool paired=!o.mirror.empty();
    const int n=static_cast<int>(p.size()), m=paired ? n/2 : n, width=m+s;
    std::vector<C> even(m*width), odd(o.odd ? m*width : 0);
    for (int i=0;i<m;++i) {
        C* top=even.data()+width*i;
        C* bottom=o.odd ? odd.data()+width*i : nullptr;
        for (int t=0;t<n;++t) {
            const Panel& src=p[o.face[t]];
            auto layers=kernels(p[o.face[i]].center,src,k,i==t);
            C h=-layers.dual/(4*pi);
            if (i==t) h+=.5;
            if (t<m) top[t]=h;
            else {
                if (bottom) bottom[t-m]=top[t-m]-h;
                top[t-m]+=h;
            }
            if (src.source>=0) top[m+src.source]+=layers.single*(force/(4*pi));
        }
        if (bottom) {
            for (int a=0;a<s;++a) bottom[m+a]=.5*(top[m+a]-top[m+o.mirror[a]]);
            for (int a=0;a<s;++a) top[m+a]-=bottom[m+a];
        }
    }
    eliminate(even,m,s);
    if (o.odd) eliminate(odd,m,s);
    std::vector<C> solution(n*s);
    for (int i=0;i<m;++i) for (int a=0;a<s;++a) {
        int idx=i*width+m+a;
        C delta=o.odd ? odd[idx] : C{};
        solution[o.face[i]*s+a]=even[idx]+delta;
        if (paired) solution[o.face[i+m]*s+a]=even[idx]-delta;
    }
    return solution;
}

}

Mesh box(Vec3 size_m, int subdivisions) {
    int n=subdivisions;
    require(n>=2 && n<=13,"BEM box subdivisions must be 2..13");
    for (double d : size_m) require(positive(d),"BEM box dimensions must be finite and positive");
    Mesh m;
    std::map<Index,int> ids;
    auto vertex=[&](Index idx) {
        auto [it,inserted]=ids.emplace(idx,static_cast<int>(m.vertices.size()));
        if (inserted) {
            Vec3 p;
            for (int d=0;d<3;++d) p[d]=size_m[d]*((idx[d]-.5*n)/n);
            m.vertices.push_back(p);
        }
        return it->second;
    };
    for (int d=0;d<3;++d) for (int side : {0,n}) {
        int u=(d+1)%3, v=(d+2)%3;
        if (side==0) std::swap(u,v);
        auto node=[&](int i,int l) {
            Index idx;
            idx[d]=side; idx[u]=i; idx[v]=l;
            return vertex(idx);
        };
        int margin=(n+1)/4;
        for (int i=0;i<n;++i) for (int l=0;l<n;++l) {
            int a=node(i,l), b=node(i+1,l), c=node(i+1,l+1), e=node(i,l+1);
            int tag=d==2 && side==n && i>=margin && l>=margin && i<n-margin && l<n-margin ? 0 : -1;
            // Preserve a half turn about z on all side faces.
            if (side==0 && d!=2) {
                m.faces.push_back({{b,c,e},tag});
                m.faces.push_back({{e,a,b},tag});
            } else {
                m.faces.push_back({{a,b,c},tag});
                m.faces.push_back({{c,e,a},tag});
            }
        }
    }
    return m;
}

Basis inspect(const Mesh& mesh) {
    Basis out;
    panels(mesh,out);
    return out;
}

namespace {
// An exterior point has zero oriented solid angle over each closed body.
// Test coplanar faces separately, including edges and vertices.
void exterior(const std::vector<Panel>& panels,const std::vector<Vec3>& points) {
    require(points.size()<=65536,"too many BEM points");
    for(auto x:points) {
        double angle=0;
        for(auto& p:panels) {
            Vec3 a=p.vertex[0]-x,b=p.vertex[1]-x,c=p.vertex[2]-x;
            double h=dot(x-p.center,p.normal);
            if(std::abs(h)<1e-10*p.edge) {
                double eps=-1e-10*p.edge*p.edge;
                require(dot(cross(a,b),p.normal)<eps || dot(cross(b,c),p.normal)<eps ||
                        dot(cross(c,a),p.normal)<eps,"point on BEM surface");
                continue;
            }
            double ra=length(a),rb=length(b),rc=length(c);
            angle+=2*std::atan2(2*p.area*h,ra*rb*rc+dot(a,b)*rc+dot(b,c)*ra+dot(c,a)*rb);
        }
        require(std::abs(angle)<1e-4,"BEM pressure point must be exterior");
    }
}
Basis calculate(const Mesh& mesh,double hz,const std::vector<Vec3>& directions,double distance_m,
                double rho,double c,bool points) {
    require(positive(hz) && positive(distance_m) && positive(rho) && positive(c),"BEM frequency, distance, density and speed must be positive");
    require(directions.size()<=65536,"BEM supports at most 65536 directions");
    if (!points) for (const auto& v : directions) require(positive(length(v)),"BEM probe direction must be finite and nonzero");
    Basis out;
    const auto p=panels(mesh,out);
    if(points) exterior(p,directions);
    int n=static_cast<int>(p.size()), s=out.sources;
    const double k=2*pi*hz/c;
    const C force=j*(2*pi*hz*rho);
    auto solution=surface(p,order(mesh,s),s,k,force);

    out.loading.resize(s*s);
    for (int i=0;i<n;++i) {
        int tag=p[i].source;
        if (tag>=0)
            for (int t=0;t<s;++t)
                out.loading[tag*s+t]+=solution[i*s+t]*(p[i].area/out.area[tag]);
    }
    out.pressure.resize(s*directions.size());
    const C phase=std::exp(-j*(k*distance_m))/(4*pi*distance_m);
    for (size_t d=0;d<directions.size();++d) {
        C* y=out.pressure.data()+s*d;
        if(points) {
            for(int i=0;i<n;++i) {
                const auto l=kernels(directions[d],p[i],k,false);
                if(p[i].source>=0) y[p[i].source]+=l.single*(force/(4*pi));
                for(int t=0;t<s;++t) y[t]+=l.dual*solution[i*s+t]/(4*pi);
            }
            continue;
        }
        Vec3 u=directions[d]*(1./length(directions[d]));
        for (int i=0;i<n;++i) {
            C g{};
            for (int t=0;t<6;++t) g+=std::exp(j*(k*dot(p[i].quad[t],u)))*(t<3 ? w0 : w1);
            g*=p[i].area*phase;
            if (p[i].source>=0) y[p[i].source]+=force*g;
            C dipole=g*j*(k*dot(p[i].normal,u));
            for (int t=0;t<s;++t) y[t]+=dipole*solution[i*s+t];
        }
    }
    for (const auto* values : {&out.pressure,&out.loading})
        for (C z : *values) if (!std::isfinite(z.real()) || !std::isfinite(z.imag()))
            throw std::runtime_error("nonfinite BEM result");
    return out;
}
}
void validate_exterior(const Mesh& mesh,const std::vector<Vec3>& points) {
    Basis info;
    exterior(panels(mesh,info),points);
}
Basis solve(const Mesh& mesh,double hz,const std::vector<Vec3>& dirs,double distance_m,double rho,double c) {
    return calculate(mesh,hz,dirs,distance_m,rho,c,false);
}
Basis solve_points(const Mesh& mesh,double hz,const std::vector<Vec3>& points,double rho,double c) {
    return calculate(mesh,hz,points,1.,rho,c,true);
}
} // namespace acusim::bem
