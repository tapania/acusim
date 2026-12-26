#include "acusim/horn.hpp"
#include "quadrature.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace acusim::horn {
namespace {
using C=Complex;
using Real=std::vector<double>;
using Vec=std::vector<C>;
constexpr double pi=std::numbers::pi;
constexpr int max_modes=28;
void require(bool ok,const char* msg) { if(!ok) throw std::invalid_argument(msg); }

using quadrature::Rule;

// B_n = sqrt(2n+1) P_n(2t-1), t=(r/a)^2. The inner product is a disk average.
// H_n(x)=integral B_n J0(x sqrt(t)) dt=(-1)^n sqrt(2n+1) 2 J_(2n+1)(x)/x.
void hankel(double x,int m,double* h) {
    if(x<.01) {
        double lead=1,q=-x*x*.25;
        for(int i=0;i<m;++i) {
            int n=2*i+1;
            h[i]=std::sqrt(double(n))*lead*(1+q/(n+1)*(1+q/(2*(n+2))));
            lead*=q/((n+1)*(n+2));
        }
        return;
    }
    const int top=2*m-1;
    double b[2*max_modes+1];
    if(x>top+1) {
        b[0]=::j0(x); b[1]=::j1(x);
        for(int i=1;i<top;++i) b[i+1]=2*i/x*b[i]-b[i-1];
    } else {
        // Miller downward recurrence. Normalize with J0 or J1 away from zeros.
        double next=0,cur=1;
        for(int i=top+36;i>=1;--i) {
            if(i<=top) b[i]=cur;
            double prev=2*i/x*cur-next;
            next=cur; cur=prev;
            if(std::abs(cur)>1e120) {
                cur*=1e-120; next*=1e-120;
                for(int l=i;l<=top;++l) b[l]*=1e-120;
            }
        }
        double scale=std::abs(cur)>std::abs(next)?::j0(x)/cur : ::j1(x)/next;
        for(int i=1;i<=top;++i) b[i]*=scale;
    }
    for(int i=0;i<m;++i) h[i]=(i%2?-2.:2.)*std::sqrt(2.*i+1)*b[2*i+1]/x;
}

// Partial pivoting in a band. Swaps touch only uneliminated columns.
// Upper fill extends by at most another half bandwidth.
template<class T> struct Band {
    int n,w,stride;
    std::vector<T> a;
    Band(int n,int width):n(n),w(width),stride(3*w+1),a(size_t(n)*stride) {}
    T& at(int i,int j) { return a[size_t(i)*stride+(j+w-i)]; }
    void eliminate(C* b,int stop) {
        for(int j=0;j<stop;++j) {
            int end=std::min(n,j+w+1), last=std::min(n,j+2*w+1);
            int p=j;
            for(int i=j+1;i<end;++i)
                if(std::abs(at(i,j))>std::abs(at(p,j))) p=i;
            if(!(std::abs(at(p,j))>1.e-28)) throw std::runtime_error("singular horn operator");
            if(p!=j) {
                std::swap(b[j],b[p]);
                for(int l=j;l<last;++l) std::swap(at(p,l),at(j,l));
            }
            auto* row=&at(j,j);
            int width=last-j;
            while(width>1 && row[width-1]==T{}) --width;
            for(int i=j+1;i<end;++i) {
                auto* dst=&at(i,j);
                if(dst[0]==T{}) continue;
                T s=dst[0]/row[0];
                for(int l=1;l<width;++l) dst[l]-=s*row[l];
                b[i]-=s*b[j];
            }
        }
    }
    void back(C* b,int stop) {
        for(int j=stop-1;j>=0;--j) {
            for(int l=j+1;l<std::min(n,j+2*w+1);++l) b[j]-=at(j,l)*b[l];
            b[j]/=at(j,j);
        }
    }
};

Vec inverse(const Vec& a,int m) {
    Vec ret(m*m);
    for(int i=0;i<m;++i) ret[i*m+i]=1.;
    Vec b=a;
    for(int j=0;j<m;++j) {
        int p=j;
        for(int k=j+1;k<m;++k)
            if(std::norm(b[k*m+j])>std::norm(b[p*m+j])) p=k;
        if(!(std::abs(b[p*m+j])>1.e-28)) throw std::runtime_error("singular horn mouth load");
        if(p!=j) for(int l=0;l<m;++l) {
            std::swap(b[p*m+l],b[j*m+l]); std::swap(ret[p*m+l],ret[j*m+l]);
        }
        C scale=1./b[j*m+j];
        for(int l=0;l<m;++l) { b[j*m+l]*=scale; ret[j*m+l]*=scale; }
        for(int k=0;k<m;++k) if(k!=j) {
            C t=b[k*m+j];
            for(int l=0;l<m;++l) { b[k*m+l]-=t*b[j*m+l]; ret[k*m+l]-=t*ret[j*m+l]; }
        }
    }
    return ret;
}

// Radial contractions of the gradient in the moving disk coordinates.
struct Radial {
    Real cross,stretch,radial;
    explicit Radial(int m):cross(m*m),stretch(m*m),radial(m*m) {
        Rule q(m+1);
        Real p(m),d(m);
        for(int a=0;a<=m;++a) {
            double t=q.x[a],u=2*t-1;
            p[0]=1; d[0]=0;
            for(int j=1;j<m;++j) {
                p[j]=((2*j-1)*u*p[j-1]-(j==1?0:(j-1)*p[j-2]))/j;
                d[j]=((2*j-1)*(u*d[j-1]+2*p[j-1])-(j==1?0:(j-1)*d[j-2]))/j;
            }
            for(int i=0;i<m;++i) for(int j=0;j<m;++j) {
                double w=q.w[a]*std::sqrt(double((2*i+1)*(2*j+1)));
                cross[i*m+j]+=w*p[i]*2*t*d[j];
                radial[i*m+j]+=w*4*t*d[i]*d[j];
                stretch[i*m+j]+=w*4*t*t*d[i]*d[j];
            }
        }
    }
};

int subdivisions(const Profile& h,int i) {
    double fraction=(h.wall[i].z-h.wall[i-1].z)/h.wall.back().z;
    return std::max(1,int(std::ceil(h.elements*fraction-1e-10)));
}
} // namespace

Geometry inspect(const Profile& h) {
    require(h.modes>=1 && h.modes<=max_modes,"horn requires 1..28 radial modes");
    require(h.elements>=1 && h.elements<=512,"horn requires 1..512 requested elements");
    require(h.wall.size()>=2 && h.wall.size()<=513 && h.wall.front().z==0,
            "horn needs 2..513 stations starting at z=0");
    Geometry g{};
    for(size_t i=0;i<h.wall.size();++i) {
        auto [z,b]=h.wall[i];
        require(b>=1e-5 && b<=100 && z>=0 && z<=100,"horn dimensions out of range");
        if(i==0) continue;
        auto [z0,a]=h.wall[i-1];
        require(z-z0>=1e-9,"horn axial positions must increase");
        g.volume+=pi*(z-z0)*(a*a+a*b+b*b)/3;
    }
    for(size_t i=1;i<h.wall.size();++i) {
        int n=subdivisions(h,int(i));
        g.max_step=std::max(g.max_step,(h.wall[i].z-h.wall[i-1].z)/n);
        g.elements+=n;
    }
    g.throat_area=pi*h.wall.front().radius*h.wall.front().radius;
    g.mouth_area=pi*h.wall.back().radius*h.wall.back().radius;
    require(g.elements<=768,"too many axial elements after profile subdivision");
    return g;
}

Vec radiation(double ka,int m) {
    require(m>=1 && m<=max_modes && ka>0 && ka<=80,"horn requires 0 < mouth ka <= 80 and 1..28 modes");
    // Angular spectrum of the outgoing half-space. Integrate in axial wavenumber
    // to remove the grazing singularity. For the evanescent tail subtract the
    // static kernel, whose Weber-Schafheitlin integral is known in closed form.
    static const Rule q(12);
    Vec z(m*m);
    for(int i=0;i<m;++i) for(int j=0;j<=i;++j) {
        double s=i+j,d=i-j;
        z[i*m+j]=C(0.,std::sqrt((2.*i+1)*(2.*j+1))/(pi*(s+.5)*(s+1.5)*(.25-d*d)));
    }
    double v[max_modes];
    auto integrate=[&](double end,int kind) {
        int pieces=std::max(1,int(std::ceil(end/4)));
        double width=end/pieces;
        for(int b=0;b<pieces;++b) for(int l=0;l<12;++l) {
            double u=(b+q.x[l])*width;
            double x=kind==0?ka*std::sin(u*pi/(2*ka)):kind==1?std::hypot(ka,u):u;
            hankel(x,m,v);
            double w=width*q.w[l]*(kind==2?-1:1);
            if(kind==0) w*=x*pi/(2*ka);
            for(int i=0;i<m;++i) {
                double s=w*v[i];
                auto* row=z.data()+i*m;
                if(kind==0) for(int j=0;j<=i;++j) row[j].real(row[j].real()+s*v[j]);
                else for(int j=0;j<=i;++j) row[j].imag(row[j].imag()+s*v[j]);
            }
        }
    };
    double end=200+8*ka+6*m;
    integrate(ka,0);
    integrate(std::sqrt(end*end-ka*ka),1);
    integrate(end,2);
    for(int i=0;i<m;++i) for(int j=0;j<=i;++j) {
        z[i*m+j]*=ka/2;
        z[j*m+i]=z[i*m+j];
    }
    return z;
}

Response solve(const Profile& h,double hz,const Real& dirs,double distance,Air air) {
    auto g=inspect(h);
    require(hz>0 && std::isfinite(hz) && air.c>0 && std::isfinite(air.c) &&
            air.rho>0 && std::isfinite(air.rho) && distance>0 && std::isfinite(distance),
            "invalid horn frequency, air or distance");
    double k=2*pi*hz/air.c, end=h.wall.back().radius, start=h.wall.front().radius;
    const int m=h.modes,n=(2*g.elements+1)*m;
    const C ik(0.,k);
    auto z=radiation(k*end,m), adm=inverse(z,m);
    Band<double> a(n,3*m-1);
    Radial basis(m);
    // Axisymmetric Helmholtz weak form divided by pi. Axial basis is
    // quadratic on each straight-sided frustum. Four points integrate the
    // resulting degree-six polynomials exactly.
    static const Rule q(4);
    int base=0;
    for(int seg=1;seg<int(h.wall.size());++seg) {
        auto [x0,r0]=h.wall[seg-1];
        auto [x1,r1]=h.wall[seg];
        int ne=subdivisions(h,seg);
        double dz=(x1-x0)/ne, slope=(r1-r0)/(x1-x0);
        for(int e=0;e<ne;++e,base+=2*m) {
            double axial[3][3]{},coupling[3][3]{},mass[3][3]{};
            for(int l=0;l<4;++l) {
                double u=q.x[l], r=r0+(e+u)*(r1-r0)/ne, w=dz*q.w[l];
                double f[3]={(1-u)*(1-2*u),4*u*(1-u),u*(2*u-1)};
                double df[3]={(4*u-3)/dz,(4-8*u)/dz,(4*u-1)/dz};
                for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
                    axial[i][j]+=w*r*r*(df[i]*df[j]-k*k*f[i]*f[j]);
                    coupling[i][j]-=w*r*slope*df[i]*f[j];
                    mass[i][j]+=w*f[i]*f[j];
                }
            }
            for(int i=0;i<3;++i) for(int j=0;j<3;++j)
                for(int p=0;p<m;++p) for(int t=0;t<m;++t) {
                    int pt=p*m+t;
                    double val=(p==t?axial[i][j]:0.)
                             +coupling[i][j]*basis.cross[pt]+coupling[j][i]*basis.cross[t*m+p]
                             +mass[i][j]*(basis.radial[pt]+slope*slope*basis.stretch[pt]);
                    a.at(base+i*m+p,base+j*m+t)+=val;
                }
        }
    }
    // p is divided by rho*c. Unit uniform inlet velocity, rigid wall,
    // v_mouth = adm * p_mouth, including all radial cross terms.
    Vec p(n); p[0]=ik*(start*start);
    // Only the outlet block is complex. Eliminate the real interior until
    // the pivot search can first touch an outlet row. Carry the remaining
    // band (including pivot fill) over to complex arithmetic at that point.
    int split=std::max(0,n-m-a.w);
    a.eliminate(p.data(),split);
    Band<C> tail(n-split,a.w);
    for(int i=split;i<n;++i)
        for(int j=std::max(split,i-a.w);j<std::min(n,i+2*a.w+1);++j)
            tail.at(i-split,j-split)=a.at(i,j);
    for(int i=0;i<m;++i) for(int j=0;j<m;++j)
        tail.at(tail.n-m+i,tail.n-m+j)+=ik*(end*end)*adm[i*m+j];
    tail.eliminate(p.data()+split,tail.n);
    tail.back(p.data()+split,tail.n);
    a.back(p.data(),split);
    Response out{};
    out.normalized=p[0];
    out.impedance=p[0]*(air.rho*air.c/g.throat_area);
    out.mouth.resize(m);
    for(int i=0;i<m;++i) for(int j=0;j<m;++j) out.mouth[i]+=adm[i*m+j]*p[n-m+j];
    double power=0;
    for(int i=0;i<m;++i) power+=std::real(p[n-m+i]*std::conj(out.mouth[i]));
    out.power_error=std::abs(power*g.mouth_area/g.throat_area-p[0].real());
    if(!std::isfinite(out.power_error) || out.power_error>1e-6*(1+std::abs(p[0])))
        throw std::runtime_error("horn power balance failed, refine or inspect conditioning");
    const C scale=ik*air.rho*air.c*(g.mouth_area/g.throat_area)*std::exp(-ik*distance)/(2*pi*distance);
    out.field.reserve(dirs.size());
    for(double mu:dirs) {
        require(std::abs(mu)<=1.0000001,"invalid horn direction cosine");
        C b{};
        if(mu>=-1.e-14) {
            double v[max_modes];
            hankel(k*end*std::sqrt(std::max(0.,1-mu*mu)),m,v);
            for(int i=0;i<m;++i) b+=v[i]*out.mouth[i];
        }
        out.field.push_back(scale*b);
    }
    return out;
}
namespace {
// Modal speed at squared fractional radius. The quadrature at the lip
// can overshoot t=1 by a few ulps.
C speed(const Vec& mouth,double t) {
    double u=2*std::clamp(t,0.,1.)-1, prev=0,cur=1;
    C velocity{};
    for(int j=0;j<int(mouth.size());++j) {
        velocity+=std::sqrt(2.*j+1)*cur*mouth[j];
        double next=((2*j+1)*u*cur-j*prev)/(j+1);
        prev=cur;
        cur=next;
    }
    return velocity;
}

// Average v exp(-ikR)/R over the disk. In rings about the probe's
// projection, r dr/R = dR eliminates the singularity even as z -> 0.
// A partial ring spans -alpha..alpha around the inward radial direction.
// The sine square mapping smooths both circle tangencies.
C near_disk(const Vec& mouth,double k,double a,double d,double z) {
    const int m=int(mouth.size());
    const Rule radial(2*m+24+int(std::ceil(1.25*k*a))), angular(2*m+12);
    C integral{};
    auto rings=[&](double low,double high,bool full) {
        if(high<=low) return;
        double r0=std::hypot(z,low), dr=(high-low)*(high+low)/(std::hypot(z,high)+r0);
        for(size_t i=0;i<radial.x.size();++i) {
            double theta=pi*.5*radial.x[i], s=std::sin(theta);
            double offset=dr*s*s, R=r0+offset;
            double r=std::sqrt(low*low+offset*(2*r0+offset));
            double alpha=full?pi:std::acos(std::clamp((r*r+(d-a)*(d+a))/(2*r*d),-1.,1.));
            C arc{};
            if(d==0) arc=speed(mouth,r*r/(a*a));
            else for(size_t j=0;j<angular.x.size();++j) {
                double b=(r-d)*(r-d)+2*r*d*(1-std::cos(alpha*angular.x[j]));
                arc+=angular.w[j]*speed(mouth,b/(a*a));
            }
            integral+=arc*std::exp(C(0,-k*R))*(radial.w[i]*dr*std::sin(2*theta)*alpha);
        }
    };
    if(d<a) rings(0,a-d,true);
    rings(std::abs(a-d),a+d,false);
    return integral/(a*a);
}
} // namespace

Response solve_points(const Profile& h,double hz,const std::vector<std::array<double,3>>& points,
                      Air air) {
    auto out=solve(h,hz,{},1,air);
    double a=h.wall.back().radius, throat=h.wall.front().radius;
    const C ik(0,2*pi*hz/air.c);
    // Disk average in t=(r/a)^2 and azimuth. Smooth periodic integrand outside
    // the near field. Use reflection symmetry to halve azimuthal work.
    double ka=ik.imag()*a;
    Rule q(h.modes+16+int(std::ceil(ka*.65)));
    int count=36+int(std::ceil(ka));
    Real cosines(count);
    for(int i=0;i<count;++i) cosines[i]=std::cos(pi*(i+.5)/count);
    Vec weights;
    for(size_t i=0;i<q.x.size();++i) {
        weights.push_back(speed(out.mouth,q.x[i])*q.w[i]);
    }
    const C scale=ik*air.rho*air.c*(a*a/(throat*throat))/(2*pi);
    for(auto [x,y,z]:points) {
        double radial=std::hypot(x,y),range=std::hypot(radial,z);
        require((z>0 || (z==0 && radial>a)) && std::isfinite(range),"invalid horn field point");
        if(range<1.5*a) {
            out.field.push_back(scale*near_disk(out.mouth,ik.imag(),a,radial,z));
            continue;
        }
        C integral{};
        for(size_t i=0;i<q.x.size();++i) {
            double r=a*std::sqrt(q.x[i]);
            double b=range*range+r*r, d=2*radial*r;
            C avg{};
            if(d==0) avg=std::exp(-ik*std::sqrt(b))/std::sqrt(b);
            else {
                for(double co:cosines) {
                    double path=std::sqrt(b-d*co);
                    avg+=std::exp(-ik*path)/path;
                }
                avg/=count;
            }
            integral+=weights[i]*avg;
        }
        out.field.push_back(scale*integral);
    }
    return out;
}
} // namespace acusim::horn
