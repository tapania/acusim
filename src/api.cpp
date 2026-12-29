#include "project.hpp"
#include <sstream>
#include <stdexcept>
#include <iomanip>

namespace acusim {
namespace {
const std::map<string,string> examples{
#include "examples.inc"
};
const std::map<string,string> jobs{
#include "jobs.inc"
};
Obj catalog() {
    Obj entries;
    for(auto& [key,v]:jobs) {
        string action=key=="parts"?"crossover":key=="field"?"simulate":key;
        string run=action=="box"?"python -m acusim.box -":"acusim "+action+" -";
        string doc=action=="simulate"?"space":action=="analyze" || action=="tolerance"?"analysis":
                   action=="room" || action=="impulse"?"space":action;
        entries[key]=Obj{{"run","acusim job "+key+" | "+run},{"docs","docs/"+doc+".md"}};
    }
    return {{"jobs",entries},{"core",List{"list","example","schema","horn-mesh","validate","simulate","diagnose","reference","optimize"}},
            {"python_modules",List{"acusim.box","acusim.measure","acusim.compare","acusim.studio"}}};
}
string table(const J& result) {
    std::ostringstream s;
    s<<std::setprecision(15);
    const auto& rows=result["samples"].array_items();
    const auto& first=rows.front();
    bool imported=result["probes"].is_array();
    s<<(imported?"hz,probe":"hz,azimuth_deg,elevation_deg")<<",spl_db,pa_real,pa_imag,watts";
    for(auto& [id,d]:first["drivers"].object_items()) {
        s<<","<<id<<"_peak_mm";
        if(!d["current_a"].is_null()) s<<","<<id<<"_z_real_ohm,"<<id<<"_z_imag_ohm";
    }
    for(auto& [id,d]:first["ducts"].object_items()) s<<","<<id<<"_peak_m_s";
    if(first["horn"].is_object())
        s<<",horn_z_real_normalized,horn_z_imag_normalized,horn_throat_peak_m_s,horn_radiated_w";
    s<<'\n';
    for(auto& row:rows) {
        size_t i=0;
        for(auto& a:result[imported?"probes":"angles_deg"].array_items()) {
            auto& field=row["fields"][i++];
            s<<row["hz"].number_value()<<',';
            if(imported) s<<a.string_value();
            else s<<a[0].number_value()<<','<<a[1].number_value();
            s<<','<<field["spl_db"].number_value()<<','<<field["pa"][0].number_value()<<','
             <<field["pa"][1].number_value()<<','<<row["watts"].number_value();
            for(auto& [id,d]:row["drivers"].object_items()) {
                s<<','<<d["peak_mm"].number_value();
                if(!d["current_a"].is_null()) {
                    if(d["z_ohm"].is_null()) s<<",,";
                    else s<<','<<d["z_ohm"][0].number_value()<<','<<d["z_ohm"][1].number_value();
                }
            }
            for(auto& [id,d]:row["ducts"].object_items()) s<<','<<d["peak_m_s"].number_value();
            if(row["horn"].is_object()) {
                auto& h=row["horn"];
                s<<','<<h["z_normalized"][0].number_value()<<','<<h["z_normalized"][1].number_value()
                 <<','<<h["throat_peak_m_s"].number_value()<<','<<h["radiated_w"].number_value();
            }
            s<<'\n';
        }
    }
    return s.str();
}
}
string execute(const string& action,const string& raw,bool summary,bool csv) {
    if(csv && (summary || (action!="simulate" && action!="reference")))
        throw std::invalid_argument("--csv requires a full simulate or reference");
    if(summary && action!="simulate" && action!="reference")
        throw std::invalid_argument("--summary needs simulate or reference");
    if(action=="catalog") return J(catalog()).dump();
    if(action=="job") {
        auto it=jobs.find(raw);
        if(it==jobs.end()) throw std::invalid_argument("unknown job, use catalog");
        return it->second;
    }
    if(action=="schema") return schema().dump();
    if(action=="list") {
        Obj names;
        for(auto& [k,v]:examples) names[k]=parse(v)["name"];
        return J(names).dump();
    }
    if(action=="example") {
        auto it=examples.find(raw);
        if(it==examples.end()) throw std::invalid_argument("unknown example, use list");
        return it->second;
    }
    if(action=="analyze") return analyze(parse(raw)).dump();
    if(action=="tolerance") return tolerance(parse(raw)).dump();
    if(action=="impulse") return impulse(parse(raw)).dump();
    if(action=="room") return room(parse(raw)).dump();
    if(action=="crossover") return crossover(parse(raw)).dump();
    if(action=="polar") return polar(parse(raw)).dump();
    if(action!="horn-mesh" && action!="validate" && action!="diagnose" && action!="simulate" && action!="reference" && action!="optimize")
        throw std::invalid_argument("unknown command "+action);
    auto output=run(action,parse(raw),summary);
    return csv?table(output):output.dump();
}
}
