#include "study.hpp"
#include <bit>
#include <numbers>
#include <stdexcept>
#include <string_view>

namespace acusim {
namespace {
constexpr double pi=std::numbers::pi;
using Vec=bem::Vec3;
using Buffer=std::vector<Complex>;
void require(bool ok,const string& msg) {
    if(!ok) throw std::invalid_argument(msg);
}
void keys(const J& job,std::initializer_list<std::string_view> names) {
    require(job.is_object(),"expected a job object");
    for(auto& [key,v]:job.object_items())
        require(std::find(names.begin(),names.end(),key)!=names.end(),"unknown option "+key);
}
double option(const J& j,const string& id,double fallback,double low,double high,bool integer=false) {
    if(!j.object_items().contains(id)) return fallback;
    double v=j[id].number_value();
    require(j[id].is_number() && low<=v && v<=high && (!integer || std::floor(v)==v),"invalid "+id);
    return v;
}
Vec position(const J& a,Vec maximum) {
    Vec p;
    require(a.array_items().size()==3,"expected xyz triple");
    for(int i=0;i<3;++i) {
        p[i]=a[i].number_value();
        require(p[i]>0 && p[i]<maximum[i],"expected a positive dimension or interior position");
    }
    return p;
}
List modes(Vec room,double c,double max_hz) {
    std::array<int,3> end;
    double count=1;
    for(int i=0;i<3;++i) {
        double n=2*max_hz*room[i]/c;
        require(n<100000,"reduce mode_max_hz");
        end[i]=int(n);
        count*=end[i]+1;
    }
    require(count<200000,"reduce mode_max_hz to limit number of room modes");
    List out;
    for(int x=0;x<=end[0];++x) for(int y=0;y<=end[1];++y) for(int z=0;z<=end[2];++z) {
        int axes=(x>0)+(y>0)+(z>0);
        if(!axes) continue;
        double f=c*.5*std::hypot(x/room[0],y/room[1],z/room[2]);
        if(f<=max_hz) out.emplace_back(Obj{{"hz",f},{"order",List{x,y,z}},
            {"kind",axes==1?"axial":axes==2?"tangential":"oblique"}});
    }
    std::stable_sort(out.begin(),out.end(),[](auto& a,auto& b){
        return a["hz"].number_value()<b["hz"].number_value();
    });
    return out;
}
struct Ray {
    int seat,source,order;
    size_t index;
    double distance,seconds,gain;
};
double level(Complex z) {
    if(!std::isfinite(std::norm(z))) throw std::runtime_error("nonfinite room result");
    return 10*std::log10(std::max(1e-30,std::norm(z)/4e-10));
}
List pair(Complex z) { return {z.real(),z.imag()}; }

void inverse_fft(Buffer& v) {
    const size_t n=v.size();
    for(size_t i=1,j=0;i<n;++i) {
        size_t mask=n>>1;
        while(j&mask) { j^=mask; mask>>=1; }
        j|=mask;
        if(i<j) std::swap(v[i],v[j]);
    }
    for(size_t length=2;length<=n;length*=2) {
        const auto rotation=std::polar(1.,2*pi/length);
        Complex phase=1.;
        for(size_t i=0;i<length/2;++i) {
            for(size_t j=i;j<n;j+=length) {
                auto a=v[j],b=phase*v[j+length/2];
                v[j]=a+b;
                v[j+length/2]=a-b;
            }
            phase*=rotation;
        }
    }
    for(auto& x:v) x/=n;
}
}

// Image receivers preserve each path's departure angle at the real speaker.
// A single field solve per frequency serves all reflections and all seats.
J room(const J& input) {
    keys(input,{"design","size_m","sources","listeners_m","absorption","order","mode_max_hz","crossover","omni_probe"});
    auto p=compile(input["design"]);
    const auto box=position(input["size_m"],{1000,1000,1000});
    const auto& seats=input["listeners_m"].array_items();
    const auto& sources=input["sources"].array_items();
    require(!seats.empty() && seats.size()<=64 && !sources.empty() && sources.size()<=16,
            "room needs 1..16 sources and 1..64 listeners");
    const double c=p.model.air.c;
    const int depth=int(option(input,"order",2,0,8,true));
    const auto& walls=input["absorption"].array_items();
    require(walls.size()==6,"six absorption coefficients required, x-/x+/y-/y+/z-/z+");
    double alpha_area=0;
    std::array<double,6> reflection;
    for(int i=0;i<6;++i) {
        auto alpha=walls[i].number_value();
        require(walls[i].is_number() && alpha>=0 && alpha<=1,"wall absorption outside [0,1]");
        reflection[i]=std::sqrt(1-alpha);
        alpha_area+=alpha*box[(i/2+1)%3]*box[(i/2+2)%3];
    }
    const double volume=box[0]*box[1]*box[2];
    auto resonances=modes(box,c,option(input,"mode_max_hz",200,0,2000));
    const bool imported=!p.external.empty();
    size_t omni=0;
    if(imported) {
        const auto& id=input["omni_probe"].string_value();
        auto it=std::find(p.probes.begin(),p.probes.end(),id);
        require(it!=p.probes.end(),"imported room needs omni_probe naming a 1 m far-field reference");
        omni=it-p.probes.begin();
        p.warnings.push_back("Imported 1 m reference treated as omnidirectional. Use only in a verified compact-source band.");
    } else {
        require(!input.object_items().contains("omni_probe"),"omni_probe only applies to imported loads");
        p.points.clear(); p.probes.clear(); p.angles.clear();
        p.distance=1;
        if(!p.mesh && (!p.spatial || p.spatial->baffled)) p.warnings.push_back("An infinite baffle has zero rear radiation. Use a cabinet mesh for rear-wall effects.");
    }
    std::vector<Ray> paths;
    List direct;
    for(size_t s=0;s<sources.size();++s) {
        auto& src=sources[s];
        keys(src,{"position_m","yaw_deg","gain_db","delay_ms","polarity"});
        Vec pos=position(src["position_m"],box);
        double yaw=option(src,"yaw_deg",0,-360,360);
        double delay=option(src,"delay_ms",0,0,10000)*.001;
        double sign=option(src,"polarity",1,-1,1);
        require(std::abs(sign)==1,"source polarity must be 1 or -1");
        double gain=sign*std::pow(10.,option(src,"gain_db",0,-300,100)/20);
        for(size_t r=0;r<seats.size();++r) {
            Vec listener=position(seats[r],box);
            for(int x=-depth;x<=depth;++x) for(int y=-depth;y<=depth;++y)
            for(int z=-depth;z<=depth;++z) {
                int order=std::abs(x)+std::abs(y)+std::abs(z);
                if(order>depth) continue;
                Vec delta{};
                double weight=gain;
                for(int a=0;a<3;++a) {
                    int i=a==0?x:a==1?y:z;
                    bool odd=std::abs(i)%2;
                    double image=(odd?(i+1)*box[a]-listener[a]:i*box[a]+listener[a]);
                    delta[a]=image-pos[a];
                    for(int t=0;t<std::abs(i);++t) weight*=reflection[2*a+((i>0)^(t%2))];
                }
                if(weight==0) continue;
                double length=std::hypot(delta[0],delta[1],delta[2]);
                require(length>.0001,"listener coincides with source");
                size_t index=omni;
                if(!imported) {
                    double az=std::remainder(std::atan2(delta[0],delta[2])*180/pi-yaw,360.);
                    double el=std::atan2(delta[1],std::hypot(delta[0],delta[2]))*180/pi;
                    index=p.angles.size();
                    p.angles.push_back({az,el});
                }
                paths.push_back({int(r),int(s),order,index,length,delay+(length-1)/c,weight/length});
                require(paths.size()<=32768 && paths.size()*p.hz.size()<=8000000,"split room paths or reduce order");
                if(!order) direct.emplace_back(Obj{{"source",int(s)},{"listener",int(r)},{"metres",length},
                                                    {"arrival_ms",1000*(delay+length/c)}});
            }
        }
    }
    require(seats.size()*p.hz.size()<=500000,"split listeners or sweep");
    Study study(p);
    if(p.mesh && study.metadata.at("elements_per_shortest_wavelength").number_value()<6)
        p.warnings.push_back("Fewer than six elements per shortest wavelength. Refine the mesh.");
    std::vector<Buffer> passive;
    if(input.object_items().contains("crossover")) passive=crossover_flows(study,input["crossover"]);
    Network net(p.model);
    Sample sample;
    List rows;
    for(size_t k=0;k<p.hz.size();++k) {
        auto& b=study.at(k);
        const double f=p.hz[k];
        if(passive.empty()) {
            if(b.load.empty()) net.solve(f,sample);
            else net.solve_loaded(f,sample,b.load);
        }
        const auto& flow=passive.empty()?sample.flow:passive[k];
        auto pressure=[&](size_t index) {
            Complex z{};
            for(size_t i=0;i<flow.size();++i) z+=b.field[index*flow.size()+i]*flow[i];
            return z;
        };
        Complex ref=imported?pressure(omni):Complex{};
        Buffer total(seats.size()),dry(seats.size());
        for(auto& ray:paths) {
            double phi=-2*pi*f*ray.seconds;
            Complex term=(imported?ref:pressure(ray.index))*ray.gain*Complex(std::cos(phi),std::sin(phi));
            total[ray.seat]+=term;
            if(!ray.order) dry[ray.seat]+=term;
        }
        double mean=0;
        List fields;
        for(size_t r=0;r<seats.size();++r) {
            mean+=std::norm(total[r]);
            fields.emplace_back(Obj{{"pa",pair(total[r])},{"spl_db",level(total[r])},
                                    {"direct_pa",pair(dry[r])},{"direct_db",level(dry[r])}});
        }
        rows.emplace_back(Obj{{"hz",f},{"fields",std::move(fields)},{"mean_energy_db",level(std::sqrt(mean/seats.size()))}});
    }
    p.warnings.push_back("Finite-order specular paths with real pressure reflections and far-field spreading. No scattering, late tail or room loading.");
    p.warnings.push_back("Rigid-wall mode frequencies and diffuse-field Sabine time are separate estimates, not added to the pressure response.");
    return Obj{{"samples",std::move(rows)},{"paths",int(paths.size())},{"order",depth},{"direct",std::move(direct)},
               {"listeners_m",input["listeners_m"]},{"modes",std::move(resonances)},{"volume_m3",volume},
               {"sabine_rt60_s",alpha_area?J(24*std::log(10.)*volume/(c*alpha_area)):J()},{"warnings",p.warnings}};
}

// Use the simulator at exact positive DFT bins. Set DC and Nyquist to zero,
// rather than inferring unobserved values or dropping a phase component.
J impulse(const J& input) {
    keys(input,{"design","sample_rate_hz","fft_size","low_hz","high_hz","taper","probe","room","crossover"});
    int n=int(option(input,"fft_size",2048,32,32768,true));
    require(std::has_single_bit(unsigned(n)),"fft_size must be a power of two");
    double fs=option(input,"sample_rate_hz",48000,10,384000);
    double low=option(input,"low_hz",0,0,fs/2),high=option(input,"high_hz",fs/2,low,fs/2);
    double taper=option(input,"taper",.05,0,.5);
    int index=int(option(input,"probe",0,0,719,true));
    bool with_room=input.object_items().contains("room"),passive=input.object_items().contains("crossover");
    const auto& model=input["design"];
    require(model.is_object() && model["boundary"].is_null(),"impulse needs a design that can be solved at exact FFT frequencies");
    compile(model); // do not hide invalid original parameters by overriding its grid
    List bins;
    int first=0;
    for(int i=1;i<n/2;++i) {
        double f=fs*i/n;
        if(f<low || f>high) continue;
        if(!first) first=i;
        bins.emplace_back(f);
    }
    require(bins.size()>=2,"band must contain at least two positive FFT bins below Nyquist");
    Obj d=model.object_items();
    d.erase("sweep"); d.erase("goal");
    d["hz"]=bins;
    J result;
    if(with_room) {
        require(input["room"].is_object(),"room must contain room options");
        Obj job=input["room"].object_items();
        require(!job.contains("design") && !job.contains("crossover"),"put design and crossover at top level");
        job["design"]=d;
        if(passive) job["crossover"]=input["crossover"];
        result=room(job);
    } else {
        // Only one probe is needed. Avoid allocating the full frequency x
        // direction product on a long transform of a multi-observer design.
        for(auto name:{"angles_deg","points_mm"}) if(d.contains(name)) {
            auto probes=d.at(name).array_items();
            require(index<int(probes.size()),"unknown impulse probe");
            d[name]=List{probes[index]};
            index=0;
        }
        if(passive) {
            require(input["crossover"].is_object(),"crossover must contain circuit options");
            Obj job=input["crossover"].object_items();
            require(!job.contains("design") && !job.contains("vary"),"impulse requires fixed crossover options");
            job["design"]=d;
            result=crossover(job);
        } else result=run("simulate",d);
    }
    auto& rows=result["samples"].array_items();
    require(index<int(rows.front()["fields"].array_items().size()),"unknown impulse probe");
    Buffer v(n);
    for(size_t j=0;j<rows.size();++j) {
        int i=first+int(j);
        auto& t=rows[j]["fields"][index]["pa"];
        double weight=1;
        if(taper) {
            double fraction=double(std::min(j+1,rows.size()-j))/(rows.size()+1);
            if(fraction<taper) weight=.5-.5*std::cos(pi*fraction/taper);
        }
        v[i]=weight*Complex(t[0].number_value(),t[1].number_value());
        v[n-i]=std::conj(v[i]);
    }
    inverse_fft(v);
    double integral=0,energy=0,tail=0;
    int peak=0;
    List impulse,step;
    for(int i=0;i<n;++i) {
        integral+=v[i].real();
        energy+=std::norm(v[i]);
        if(i>=n*9/10) tail+=std::norm(v[i]);
        if(std::abs(v[i].real())>std::abs(v[peak].real())) peak=i;
        impulse.emplace_back(v[i].real());
        step.emplace_back(integral);
    }
    auto warnings=result["warnings"].array_items();
    warnings.emplace_back("Periodic band-limited inverse DFT with zero DC and Nyquist. Check wraparound and pre-ringing by lengthening the record.");
    return Obj{{"sample_rate_hz",fs},{"fft_size",n},{"bin_hz",fs/n},{"taper",taper},
               {"band_hz",List{bins.front(),bins.back()}},{"impulse_pa",std::move(impulse)},{"step_pa",std::move(step)},
               {"peak_ms",energy?J(1000*peak/fs):J()},{"last_tenth_energy_fraction",energy?J(tail/energy):J()},
               {"warnings",std::move(warnings)}};
}
} // namespace acusim
