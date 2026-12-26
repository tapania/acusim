#include "reconstruction.hpp"

namespace acusim::bem {
using namespace detail;
namespace {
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
std::vector<C> surface(const std::vector<Panel>& p,const Ordering& o,
                       const std::vector<Stencil>& st,int s,double k,C force) {
    const bool paired=!o.mirror.empty();
    const int n=static_cast<int>(p.size()), m=paired ? n/2 : n, width=m+s;
    std::vector<C> even(m*width), odd(o.odd ? m*width : 0);
    std::vector<C> row(n);
    for (int i=0;i<m;++i) {
        std::fill(row.begin(),row.end(),C{});
        row[o.face[i]]=.5;
        C* top=even.data()+width*i;
        C* bottom=o.odd ? odd.data()+width*i : nullptr;
        for (int t=0;t<n;++t) {
            const Panel& src=p[t];
            auto h=kernels(p[o.face[i]].center,src,k,st[t],o.face[i]==t);
            row[t]-=h.dual/(4*pi);
            st[t].scatter(h.u/(4*pi),h.v/(4*pi),[&](int f,C v){row[f]-=v;});
            if (src.source>=0) top[m+src.source]+=h.single*(force/(4*pi));
        }
        for(int t=0;t<m;++t) {
            C a=row[o.face[t]], b=paired?row[o.face[t+m]]:C{};
            top[t]=a+b;
            if(bottom) bottom[t]=a-b;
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
    auto st=stencils(mesh,p);
    auto solution=surface(p,order(mesh,s),st,s,k,force);
    std::vector<Gradient> grad(n*s);
    for(int i=0;i<n;++i) for(int a=0;a<s;++a)
        grad[i*s+a]=st[i].gradient([&](int f){return solution[f*s+a];});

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
        Vec3 x=directions[d];
        if(!points) x=x*(1./length(x));
        for (int i=0;i<n;++i) {
            auto h=points?kernels(x,p[i],k,st[i],false):far_layers(x,p[i],k,st[i]);
            if (p[i].source>=0) y[p[i].source]+=force*h.single;
            for (int t=0;t<s;++t)
                y[t]+=pressure_term(h,solution[i*s+t],grad[i*s+t]);
        }
        for(int t=0;t<s;++t) y[t]*=points?1./(4*pi):phase;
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
