#include "study.hpp"
#include <numbers>
#include <numeric>
#include <random>
#include <stdexcept>

namespace acusim {
namespace {
constexpr double pi=std::numbers::pi;
void require(bool ok,const string& msg) {
    if(!ok) throw std::invalid_argument(msg);
}
double number(const J& job,const string& key,double fallback,double lo,double hi,bool integer=false) {
    if(!job.object_items().count(key)) return fallback;
    double v=job[key].number_value();
    require(job[key].is_number() && v>=lo && v<=hi && (!integer || std::floor(v)==v),"invalid "+key);
    return v;
}
Complex phasor(const J& z) { return {z[0].number_value(),z[1].number_value()}; }
struct Limit {
    double db=0,hz=0;
    string name;
    void add(double f,const string& id,double value,double maximum,bool power=false) {
        if(value<=0 || maximum<=0) return;
        double margin=(power?10:20)*(std::log10(maximum)-std::log10(value));
        if(name.empty() || margin<db) { db=margin; name=id; hz=f; }
    }
    J result() const {
        if(name.empty()) return J();
        return Obj{{"margin_db",db},{"constraint",name},{"hz",hz}};
    }
};
struct Range {
    double lo=0, hi=0, low_f=0, high_f=0;
    void add(double f,double value) {
        if(!low_f || value<lo) { low_f=f; lo=value; }
        if(!high_f || value>hi) { high_f=f; hi=value; }
    }
    J result() const {
        if(!low_f) return J();
        return Obj{{"min",lo},{"min_hz",low_f},{"max",hi},{"max_hz",high_f}};
    }
};

// All crossings, including internal notches. Never extrapolate a corner
// outside the sweep. The reported pair bounds the lobe containing the peak.
Obj corners(const std::vector<double>& f,const std::vector<double>& level,size_t peak,double threshold) {
    J lower,upper;
    List all;
    for(size_t k=1;k<f.size();++k) {
        bool up=level[k-1]<threshold && level[k]>=threshold;
        bool down=level[k-1]>=threshold && level[k]<threshold;
        if(!up && !down) continue;
        double t=(threshold-level[k-1])/(level[k]-level[k-1]);
        double at=std::exp(std::lerp(std::log(f[k-1]),std::log(f[k]),t));
        all.emplace_back(Obj{{"hz",at},{"rising",up}});
        if(up && k<=peak) lower=at;
        if(down && k>peak && upper.is_null()) upper=at;
    }
    if(level[peak]<threshold) lower=upper=J();
    return {{"threshold_db",threshold},{"lower_hz",lower},{"upper_hz",upper},{"crossings",std::move(all)}};
}
}

J analyze(const J& input) {
    const bool wrapped=input.object_items().count("design");
    const auto& d=wrapped?input["design"]:input;
    J opt=wrapped?input:J();
    for(auto& [key,v]:opt.object_items())
        require(key=="design" || key=="probe" || key=="reference_db" || key=="unwrap_delay_ms" ||
                key=="crossover","unknown analyze option "+key);
    bool passive=opt.object_items().count("crossover");
    auto& circuit=opt["crossover"];
    J result;
    if(passive) {
        require(circuit.is_object() && !circuit.object_items().count("design"),"provide crossover options without a nested design");
        require(!circuit.object_items().contains("vary"),"analyze needs fixed crossover options from search.job");
        auto job=circuit.object_items();
        job["design"]=d;
        result=crossover(job);
    } else result=run("simulate",d);
    auto& rows=result["samples"].array_items();
    auto& names=result["probes"].array_items();
    int index=0;
    if(opt["probe"].is_string()) {
        auto it=std::find(names.begin(),names.end(),opt["probe"]);
        require(it!=names.end(),"unknown probe ID");
        index=int(it-names.begin());
    } else index=int(number(opt,"probe",0,0,rows.front()["fields"].array_items().size()-1,true));

    const double speed=d["air"]["c"].is_number()?d["air"]["c"].number_value():343;
    const double delay=number(opt,"unwrap_delay_ms",1000*result["distance_m"].number_value()/speed,-1e6,1e6);
    auto& goal=d["goal"];
    auto& band=goal["band_hz"];
    const size_t n=rows.size();
    size_t peak=0,in_band=0;
    double sum=0;
    std::vector<double> hz(n),level(n),unwrapped(n),phase(n);
    std::vector<bool> valid(n);
    List jumps,warnings=result["warnings"].array_items();
    for(size_t k=0;k<n;++k) {
        auto& field=rows[k]["fields"][index];
        hz[k]=rows[k]["hz"].number_value();
        level[k]=field["spl_db"].number_value();
        // Suppress phase estimates from numerical residue at blocked ports and nulls.
        valid[k]=level[k]>-180;
        if(band.is_null() || (hz[k]>=band[0].number_value() && hz[k]<=band[1].number_value())) {
            if(in_band==0 || level[k]>level[peak]) peak=k;
            sum+=level[k]; ++in_band;
        }
        phase[k]=std::arg(phasor(field["pa"]));
        unwrapped[k]=phase[k];
        if(k && valid[k-1] && valid[k]) {
            double advance=2*pi*.001*delay*(hz[k]-hz[k-1]);
            double step=std::remainder(phase[k]-phase[k-1]+advance,2*pi);
            if(std::abs(step)>.8*pi) jumps.emplace_back(List{hz[k-1],hz[k]});
            unwrapped[k]=unwrapped[k-1]+step-advance;
        }
    }
    double reference=number(opt,"reference_db",sum/in_band,-300,300);
    Obj cutoffs;
    for(int db:{3,6,10}) cutoffs["f"+std::to_string(db)]=corners(hz,level,peak,reference-db);
    if(!jumps.empty()) warnings.push_back("Large phase steps after delay compensation. Refine the reported intervals.");
    warnings.emplace_back("Delay requires resolved phase. Linear SPL limits use only supplied constraints. Check compression and heat separately.");
    List samples;
    std::map<string,Range> impedances;
    Range group;
    Limit overall;
    for(size_t k=0;k<n;++k) {
        auto& r=rows[k];
        double f=hz[k];
        J gd;
        if(k && k+1<n && valid[k] && valid[k-1] && valid[k+1]) {
            double a=f-hz[k-1],b=hz[k+1]-f;
            // Unequally spaced three-point derivative, exact for quadratic phase.
            double v=-1000/(2*pi)*(b*(unwrapped[k]-unwrapped[k-1])/a+
                                    a*(unwrapped[k+1]-unwrapped[k])/b)/(a+b);
            gd=v;
            group.add(f,v);
        }
        Limit limit;
        limit.add(f,"goal.max_w",r["watts"].number_value(),goal["max_w"].number_value(),true);
        Obj electrical;
        for(auto& [name,driver]:r["drivers"].object_items()) {
            auto& spec=d["drivers"][name];
            const string id="drivers."+name+".";
            double x=driver["peak_mm"].number_value();
            limit.add(f,id+"xmax_mm",x,spec["xmax_mm"].number_value());
            limit.add(f,"goal.max_peak_mm:"+name,x,goal["max_peak_mm"].number_value());
            if(driver["voltage_v"].is_null()) continue;
            double v=std::abs(phasor(driver["voltage_v"])),i=std::abs(phasor(driver["current_a"]));
            limit.add(f,id+"max_v_rms",v,spec["max_v_rms"].number_value());
            limit.add(f,id+"max_a_rms",i,spec["max_a_rms"].number_value());
            Obj motor{{"rms_v",v},{"rms_a",i},{"va",v*i},{"watts",driver["watts"]},
                      {"copper_w",i*i*spec["re_ohm"].number_value()},{"abs_z_ohm",J()},{"z_phase_deg",J()}};
            if(!driver["z_ohm"].is_null()) {
                auto z=phasor(driver["z_ohm"]);
                motor["abs_z_ohm"]=std::abs(z);
                if(std::abs(z)>0) motor["z_phase_deg"]=std::arg(z)*180/pi;
                impedances[name].add(f,std::abs(z));
            }
            electrical[name]=std::move(motor);
        }
        if(r["horn"].is_object())
            limit.add(f,"horn.throat_peak_m_s",r["horn"]["throat_peak_m_s"].number_value(),goal["max_duct_m_s"].number_value());
        for(auto& [name,duct]:r["ducts"].object_items())
            limit.add(f,"ducts."+name+".peak_m_s",duct["peak_m_s"].number_value(),goal["max_duct_m_s"].number_value());
        if(passive) {
            limit.add(f,"crossover.max_a_rms",std::abs(phasor(r["input"]["current_a"])),circuit["max_a_rms"].number_value());
            for(auto& [id,part]:r["parts"].object_items())
                limit.add(f,"parts."+id+".max_w",part["watts"].number_value(),circuit["parts"][id]["max_w"].number_value(),true);
        }
        if(!limit.name.empty() && (overall.name.empty() || limit.db<overall.db)) overall=limit;
        samples.emplace_back(Obj{{"hz",f},{"spl_db",level[k]},{"group_delay_ms",gd},
            {"phase_deg",valid[k]?J(phase[k]*180/pi):J()},
            {"unwrapped_deg",valid[k]?J(unwrapped[k]*180/pi):J()},
            {"drivers",std::move(electrical)},{"limit",limit.result()},
            {"linear_limit_spl_db",valid[k] && !limit.name.empty()?J(level[k]+limit.db):J()}});
    }
    Obj z;
    for(auto& [id,r]:impedances) z[id]=r.result();
    return Obj{{"samples",std::move(samples)},{"summary",result["summary"]},{"warnings",std::move(warnings)},
               {"probe",names.empty()?J(index):names[index]},{"reference_db",reference},{"unwrap_delay_ms",delay},
               {"corners",std::move(cutoffs)},{"largest_phase_steps_hz",std::move(jumps)},
               {"group_delay_ms",group.result()},{"impedance_ohm",std::move(z)},{"sweep_limit",overall.result()}};
}

// Independent stratified samples plus two one-at-a-time endpoints per
// parameter. Compile the acoustic operator once, then only retune the network.
J tolerance(const J& input) {
    for(auto& [key,v]:input.object_items())
        require(key=="design" || key=="ranges" || key=="samples" || key=="seed","unknown tolerance option "+key);
    require(input["ranges"].is_object(),"tolerance needs ranges");
    int count=int(number(input,"samples",128,2,10000,true));
    int seed=int(number(input,"seed",0,0,1000000,true));
    const auto& original=input["design"];
    require(original.is_object(),"tolerance needs a design");
    validate_structure(original);
    Obj design=original.object_items(),goal=original["goal"].object_items();
    goal["vary"]=input["ranges"];
    design["goal"]=std::move(goal);
    auto p=compile(design,true);
    const auto& knobs=p.knobs;
    const size_t nf=p.hz.size(),n=knobs.size();
    size_t runs=1+2*n+count;
    require(runs*nf<=4000000,"split tolerance runs or reduce frequencies");
    Study study(p);
    if(p.mesh && study.metadata.at("elements_per_shortest_wavelength").number_value()<6)
        p.warnings.push_back("Fewer than six elements per shortest wavelength. Refine the mesh.");
    std::vector<double> center;
    for(auto& k:knobs) center.push_back(k.initial);
    using Point=std::vector<double>;
    std::vector<Point> x(runs,center);
    std::mt19937 rng(seed);
    auto random=[&](){return std::ldexp(double(rng()),-32);};
    for(size_t j=0;j<n;++j) {
        auto& k=knobs[j];
        x[2*j+1][j]=k.low;
        x[2*j+2][j]=k.high;
        std::vector<int> perm(count);
        std::iota(perm.begin(),perm.end(),0);
        for(int i=count-1;i>0;--i) std::swap(perm[i],perm[int(random()*(i+1))]);
        for(int i=0;i<count;++i)
            x[i+1+2*n][j]=std::lerp(k.low,k.high,(perm[i]+random())/count);
    }
    std::vector<Score> scores(runs);
    std::vector<double> db(nf*runs);
    std::vector<Trial> work;
    for(int t=0;t<p.threads;++t) work.emplace_back(p.model);
    parallel(p.threads,int(runs),[&](int worker,int i) {
        auto& w=work[worker];
        w.set(p,x[i]);
        scores[i]=w.evaluate(study,nullptr,nullptr,false,nullptr,db.data()+i*nf);
    });

    List effects;
    for(size_t j=0;j<n;++j) {
        size_t a=2*j+1,b=a+1,imax=p.band_begin;
        double change=-1;
        for(size_t f=p.band_begin;f<p.band_end;++f) {
            double diff=std::abs(db[b*nf+f]-db[a*nf+f]);
            if(diff>change) { change=diff; imax=f; }
        }
        effects.emplace_back(Obj{{"parameter",knobs[j].path},{"hz",p.hz[imax]},
            {"max_endpoint_delta_db",change},{"low",scores[a].summary()},{"high",scores[b].summary()}});
    }
    std::stable_sort(effects.begin(),effects.end(),[](const auto& a,const auto& b) {
        return a["max_endpoint_delta_db"].number_value()>b["max_endpoint_delta_db"].number_value();
    });

    size_t start=2*n+1,worst=start;
    int passed=0;
    List trials,envelope;
    for(size_t i=start;i<runs;++i) {
        if(scores[i].violation==0) ++passed;
        if(scores[worst].better(scores[i])) worst=i;
        Obj values;
        for(size_t j=0;j<n;++j) values[knobs[j].path]=x[i][j];
        trials.emplace_back(Obj{{"values",std::move(values)},{"summary",scores[i].summary()}});
    }
    Point y(count);
    auto quantile=[&](double q) {
        double index=q*(count-1);
        auto lo=size_t(index);
        return std::lerp(y[lo],y[lo+1],index-lo);
    };
    for(size_t f=0;f<nf;++f) {
        for(int i=0;i<count;++i) y[i]=db[(i+start)*nf+f];
        std::sort(y.begin(),y.end());
        envelope.emplace_back(Obj{{"hz",p.hz[f]},{"nominal_db",db[f]},
            {"min_db",y.front()},{"p05_db",quantile(.05)},{"p50_db",quantile(.5)},
            {"p95_db",quantile(.95)},{"max_db",y.back()}});
    }

    auto base=original.object_items();
    if(original["goal"].is_object()) {
        auto g=original["goal"].object_items();
        // An optimizer's old bounds need not contain a manufactured sample.
        g.erase("vary");
        base["goal"]=std::move(g);
    }
    p.warnings.push_back("Independent uniform ranges. Fractions describe these samples only. Endpoint effects omit interactions.");
    return Obj{{"seed",seed},{"samples",count},{"passed",passed},{"nominal",scores.front().summary()},
               {"ranges",input["ranges"]},{"trials",std::move(trials)},{"envelope",std::move(envelope)},
               {"sensitivity",std::move(effects)},{"worst_index",int(worst-start)},
               {"worst_design",tuned(base,knobs,x[worst])},{"warnings",p.warnings},
               {"bem_solves",p.mesh?int(nf):0},{"network_sweeps",int(runs)}};
}

} // namespace acusim
