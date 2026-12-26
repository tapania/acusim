#include "acusim/horn3d.hpp"
#include "reconstruction.hpp"

namespace acusim::horn3d {
namespace {
using namespace bem::detail;
using Points=std::vector<Vec3>;
using Vec=std::vector<C>;

// Map a square grid to a section, preserving both reflection symmetries.
Vec3 point(Section s,int x,int y,int n) {
    double a=double(x)/n,b=double(y)/n,d=std::max(std::abs(a),std::abs(b));
    if(s.exponent && d>0) {
        double g=std::pow(std::pow(std::abs(a)/d,s.exponent)+std::pow(std::abs(b)/d,s.exponent),
                          -1./s.exponent);
        a*=g; b*=g;
    }
    return {s.x+.5*s.width*a,s.y+.5*s.height*b,s.z};
}
struct Builder {
    Geometry g;
    int n;
    int vertex(Vec3 p) {
        g.mesh.vertices.push_back(p);
        return int(g.mesh.vertices.size())-1;
    }
    void quad(int a,int b,int c,int d,bool reverse,bool flip,int tag=-1) {
        if(reverse) std::swap(b,d);
        if(flip) { int first=a; a=b; b=c; c=d; d=first; }
        g.mesh.faces.push_back({{a,b,c},tag});
        g.mesh.faces.push_back({{a,c,d},tag});
    }
    // Perimeter, CCW seen from the mouth, starts at bottom left.
    std::vector<int> ring(Section s) {
        std::vector<int> ids;
        for(int side=0;side<4;++side) for(int i=-n;i<n;++i) {
            int x=i,y=-n;
            for(int j=0;j<side;++j) { std::swap(x,y); x=-x; }
            ids.push_back(vertex(point(s,x,y,n)));
        }
        return ids;
    }
    void cap(Section s,const std::vector<int>& ids,bool down,int tag) {
        int d=2*n;
        std::vector<int> grid((d+1)*(d+1));
        auto at=[&](int i,int j)->int& { return grid[i+(d+1)*j]; };
        for(int y=0;y<=d;++y) for(int x=0;x<=d;++x) {
            at(x,y)=y==0?ids[x]:x==d?ids[d+y]:y==d?ids[3*d-x]:
                    x==0?ids[4*d-y]:vertex(point(s,x-n,y-n,n));
            if(x && y) quad(at(x-1,y-1),at(x,y-1),at(x,y),at(x-1,y),down,(x>n)!=(y>n),tag);
        }
    }
    void join(const std::vector<int>& a,const std::vector<int>& b,bool reverse) {
        for(int i=0;i<8*n;++i) {
            int z=(i+1)%(8*n);
            quad(a[i],a[z],b[z],b[i],reverse,i%(2*n)>=n);
        }
    }
};

double volume(const bem::Mesh& mesh) {
    double v=0;
    for(auto& f:mesh.faces) {
        auto [a,b,c]=f.vertices;
        auto& p=mesh.vertices;
        v+=dot(p[a],cross(p[b],p[c]))/6;
    }
    return v;
}

// All reductions use exact permutations, including the face tags. In the
// absence of symmetry every triangle keeps its own independent unknown.
struct Domain {
    std::vector<Panel> p;
    std::vector<int> index,rep,port;
    Info info;
    int m=0, nm=0;
    bool coupled=false;
    explicit Domain(const Geometry& g) {
        bem::Basis b;
        coupled=!g.baffled && std::any_of(g.mesh.faces.begin(),g.mesh.faces.end(),
                                         [](auto f){return f.source==2;});
        if(coupled) {
            // Validate two watertight domains sharing one set of mouth triangles.
            bem::Mesh inner{g.mesh.vertices,{}},outer{g.mesh.vertices,{}};
            require(g.mesh.faces.size()<=12288,"too many horn3d triangles");
            for(auto f:g.mesh.faces) {
                require(f.source>=-1 && f.source<=2,"bad horn3d tag");
                if(f.source!=2) inner.faces.push_back(f);
                if(f.source>0) {
                    f.source=f.source==1?0:-1;
                    outer.faces.push_back(f);
                }
            }
            bem::Basis outside;
            auto walls=panels(inner,b,12288),shell=panels(outer,outside,12288);
            require(b.sources==2,"horn3d requires a tagged throat and aperture");
            info.volume=volume(inner);
            info.max_edge=std::max(b.max_edge,outside.max_edge);
            size_t i=0,o=0;
            for(auto f:g.mesh.faces) {
                if(f.source==2) p.push_back(shell[o]);
                else p.push_back(walls[i++]);
                if(f.source>0) ++o;
                p.back().source=f.source;
            }
        } else {
            p=panels(g.mesh,b,12288);
            require(b.sources==(g.baffled?2:1),"horn3d needs throat tag 0 and a valid aperture");
            info.max_edge=b.max_edge;
            info.volume=g.baffled?volume(g.mesh):g.air_volume;
        }
        info.throat_area=b.area[0];
        info.faces=int(p.size());
        require(info.volume>=0 && std::isfinite(info.volume),"invalid horn3d air volume");
        if(g.baffled || coupled) info.mouth_area=b.area[1];
        for(auto& t:p) {
            if(g.baffled) {
                for(auto v:t.vertex) require(v[2]<=0,"baffled horn3d must lie at or behind z=0");
                if(t.source==1) require(t.normal[2]>.9999999 && t.center[2]==0,
                                      "horn3d mouth must lie on z=0 facing forward");
                else require(t.center[2]<0,"tag all faces on the mouth plane as aperture");
            }
        }
        int n=int(p.size());
        std::vector<int> parent(n);
        std::iota(parent.begin(),parent.end(),0);
        auto root=[&](int i){while(i!=parent[i]) i=parent[i];return i;};
        if(g.symmetry) {
            std::map<Vec3,int> ids;
            std::map<Index,int> faces;
            for(int i=0;i<n;++i) {
                auto f=g.mesh.faces[i].vertices;
                for(int v:f) ids[g.mesh.vertices[v]]=v;
                std::sort(f.begin(),f.end());
                faces[f]=i;
            }
            for(int mask:{1,2,3}) {
                std::vector<int> perm;
                for(int i=0;i<n;++i) {
                    Index f{};
                    for(int t=0;t<3;++t) {
                        auto v=p[i].vertex[t];
                        if(mask&1) v[0]=-v[0];
                        if(mask&2) v[1]=-v[1];
                        auto it=ids.find(v);
                        f[t]=it==ids.end()?-1:it->second;
                    }
                    std::sort(f.begin(),f.end());
                    auto it=faces.find(f);
                    if(it==faces.end() || p[it->second].source!=p[i].source) break;
                    perm.push_back(it->second);
                }
                if(int(perm.size())!=n) continue;
                bool ok=true;
                for(int i=0;i<n;++i) ok&=perm[perm[i]]==i;
                if(!ok) continue;
                ++info.reflections;
                for(int i=0;i<n;++i) parent[root(i)]=root(perm[i]);
            }
        }
        index.resize(n);
        for(int i=0;i<n;++i) if(root(i)==i) {
            index[i]=m++;
            rep.push_back(i);
            port.push_back(p[i].source==1?nm++:-1);
        }
        for(int i=0;i<n;++i) index[i]=index[root(i)];
        info.unknowns=m+nm;
        require(m+nm<=3072,"horn3d exceeds 3072 independent unknowns, reduce resolution or preserve mirror symmetry");
    }
    std::vector<bool> probes(const Points& pts,bool baffled) const {
        std::vector<bool> inside;
        for(auto x:pts) {
            double sum=0,outer=0;
            require(std::isfinite(length(x)),"invalid horn3d probe");
            for(auto& t:p) {
                auto a=t.vertex[0]-x,b=t.vertex[1]-x,c=t.vertex[2]-x;
                double h=dot(x-t.center,t.normal);
                if(std::abs(h)<1e-10*t.edge) {
                    double eps=-1e-10*t.edge*t.edge;
                    require(dot(cross(a,b),t.normal)<eps || dot(cross(b,c),t.normal)<eps ||
                            dot(cross(c,a),t.normal)<eps,"probe on horn3d boundary");
                } else {
                    double ra=length(a),rb=length(b),rc=length(c);
                    double omega=2*std::atan2(2*t.area*h,ra*rb*rc+dot(a,b)*rc+dot(b,c)*ra+dot(c,a)*rb);
                    if(t.source!=2) sum+=omega;
                    if(t.source>0) outer+=omega;
                }
            }
            if(baffled) require(x[2]>0 || (x[2]<0 && std::abs(sum+4*pi)<1e-5),
                                 "probe must be in front of the baffle or inside the horn");
            else if(coupled) require(std::abs(outer-sum)<1e-5,"probe inside horn shell");
            else require(std::abs(sum)<1e-5,"probe inside the horn solid");
            inside.push_back(std::abs(sum+4*pi)<1e-5);
        }
        return inside;
    }
};

Response run(const Geometry& g,double hz,const Points& dirs,double distance,Air air,bool finite) {
    require(positive(hz) && positive(distance) && positive(air.c) && positive(air.rho),
            "invalid horn3d frequency, distance or medium");
    Domain d(g);
    auto inside=finite?d.probes(dirs,g.baffled):std::vector<bool>{};
    double k=2*pi*hz/air.c;
    C ik=j*k;
    bool enclosed=g.baffled || d.coupled;
    int n=d.info.unknowns, stride=n+1;
    Vec a(size_t(n)*stride);
    auto& p=d.p;
    auto st=stencils(g.mesh,p,enclosed);
    // Scale pressure by rho*c. Use a single shared pair (p, v) per
    // aperture panel. The exterior and interior use opposite flux signs.
    for(int i=0;i<d.m;++i) {
        C* row=a.data()+i*stride;
        C* match=d.port[i]<0?nullptr:a.data()+(d.m+d.port[i])*stride;
        bool outside=!enclosed || p[d.rep[i]].source==2;
        row[i]=.5;
        if(match) match[i]=g.baffled?1.:.5;
        for(int l=0;l<int(p.size());++l) {
            int tag=p[l].source;
            bool same=!d.coupled || tag==1 || outside==(tag==2);
            if(!same && !match) continue;
            auto h=kernels(p[d.rep[i]].center,p[l],k,st[l],d.rep[i]==l,tag==2);
            int t=d.index[l];
            if(same) row[t]+=(outside?-1.:1.)*h.dual/(4*pi);
            if(match && d.coupled && tag>0) match[t]-=h.dual/(4*pi);
            st[l].scatter(h.u/(4*pi),h.v/(4*pi),[&](int f,C c) {
                if(same) row[d.index[f]]+=outside?-c:c;
                if(match && d.coupled && tag>0) match[d.index[f]]-=c;
            });
            if(tag==0) row[n]+=ik*h.single/(4*pi);
            if(tag==1) {
                C s=ik*h.single/(4*pi);
                row[d.m+d.port[t]]+=outside?-s:s;
                if(match) match[d.m+d.port[t]]-=g.baffled?2.*s:s;
            }
        }
    }
    eliminate(a,n,1);
    auto get=[&](int i){return a[i*stride+n];};
    Response out{};
    C z{};
    double power=0;
    Vec v(p.size());
    for(int i=0;i<int(p.size());++i) {
        int t=d.index[i];
        C value=get(t);
        out.pressure.push_back(value);
        if(p[i].source==0) { z+=p[i].area*value; v[i]=1.; }
        if(p[i].source==1) {
            v[i]=get(d.m+d.port[t]);
            out.velocity.push_back(v[i]);
            power+=p[i].area*std::real(value*std::conj(v[i]));
        }
    }
    if(enclosed) out.aperture_power_error=std::abs(z.real()-power)/d.info.throat_area;
    double factor=air.rho*air.c/d.info.throat_area;
    out.impedance=z*(factor/d.info.throat_area);
    require(std::isfinite(std::abs(out.impedance)) && std::isfinite(out.aperture_power_error),
            "nonfinite horn3d result");
    if(out.impedance.real()<0)
        throw std::runtime_error("non-passive horn3d response, refine the mesh or check the geometry");
    std::vector<Gradient> grad;
    for(auto& basis:st) grad.push_back(basis.gradient([&](int f){return out.pressure[f];}));
    C far=std::exp(-ik*distance)/distance;
    for(size_t probe=0;probe<dirs.size();++probe) {
        auto x=dirs[probe];
        bool interior=finite && inside[probe];
        if(!finite) {
            require(positive(length(x)),"invalid horn3d direction");
            x=x*(1./length(x));
        }
        C sum{};
        bool front=g.baffled && (!finite || x[2]>0);
        if(!finite && front && x[2]<-1.e-14) {out.field.emplace_back(); continue;}
        for(int l=0;l<int(p.size());++l) {
            auto& t=p[l];
            if(front && t.source!=1) continue;
            if(d.coupled && (interior?t.source==2:t.source<=0)) continue;
            auto h=finite?kernels(x,t,k,st[l],false,t.source==2):far_layers(x,t,k,st[l]);
            C source=ik*v[l]*h.single;
            if(front) sum+=2.*source;
            else {
                C dipole=pressure_term(h,out.pressure[l],grad[l]);
                if(interior) sum+=(t.source==1?-source:source)-dipole;
                else sum+=source+dipole;
            }
        }
        C value=sum*(factor/(4*pi))*(finite?C(1.):far);
        require(std::isfinite(std::abs(value)),"nonfinite horn3d field");
        out.field.push_back(value);
    }
    return out;
}
} // namespace

Geometry loft(const std::vector<Section>& wall,int cells,double shell) {
    using namespace bem::detail;
    require(wall.size()>=2 && wall.size()<=257 && cells>=2 && cells<=48 && cells%2==0,
            "horn3d needs 2..257 stations and even cells in 2..48");
    require(shell>=0 && std::isfinite(shell) && wall.front().z==0,"invalid shell or starting z");
    std::vector<Section> sections=wall;
    double last=-1;
    for(auto& s:sections) {
        require(s.z>last && s.z<=100 && positive(s.width) && positive(s.height) &&
                std::isfinite(s.x+s.y) && (s.exponent==0 || (s.exponent>=1 && s.exponent<=64)),
                "invalid horn3d dimensions, exponent or axial order");
        last=s.z;
        s.z-=wall.back().z;
    }
    Builder b{{},cells/2};
    auto ids=b.ring(sections[0]);
    b.cap(sections[0],ids,true,0);
    for(size_t i=1;i<sections.size();++i) {
        auto next=b.ring(sections[i]);
        b.join(ids,next,false);
        ids=std::move(next);
    }
    b.cap(sections.back(),ids,false,1);
    if(shell) {
        b.g.baffled=false;
        auto first=b.g.mesh.faces.size();
        for(auto it=sections.rbegin();it!=sections.rend();++it) {
            auto s=*it;
            s.width+=2*shell; s.height+=2*shell;
            auto next=b.ring(s);
            b.join(ids,next,true);
            ids=std::move(next);
            if(it+1==sections.rend()) {
                s.z-=shell;
                auto back=b.ring(s);
                b.join(ids,back,true);
                b.cap(s,back,true,-1);
            }
        }
        for(size_t i=first;i<b.g.mesh.faces.size();++i) b.g.mesh.faces[i].source=2;
    }
    return std::move(b.g);
}
Info inspect(const Geometry& g) { return Domain(g).info; }
void validate_points(const Geometry& g,const Points& pts) { Domain(g).probes(pts,g.baffled); }
Response solve(const Geometry& g,double f,const Points& dirs,double r,Air air) {
    return run(g,f,dirs,r,air,false);
}
Response solve_points(const Geometry& g,double f,const Points& pts,Air air) {
    return run(g,f,pts,1,air,true);
}
} // namespace acusim::horn3d
