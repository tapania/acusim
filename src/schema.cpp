#include "project.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace acusim {
namespace {
J num(double lo=1e-12,double hi=1e9) {
    return Obj{{"type","number"},{"minimum",lo},{"maximum",hi}};
}
J integer(int lo,int hi) {
    return Obj{{"type","integer"},{"minimum",lo},{"maximum",hi}};
}
J arr(J items,int lo,int hi) {
    return Obj{{"type","array"},{"minItems",lo},{"maxItems",hi},{"items",items}};
}
J object(Obj props,List required={}) {
    return Obj{{"type","object"},{"properties",props},{"required",required},{"additionalProperties",false}};
}
J named(J item,int lo,int hi) {
    return Obj{{"type","object"},{"propertyNames",Obj{{"pattern","^[A-Za-z0-9_-]+$"}}},
               {"minProperties",lo},{"maxProperties",hi},{"additionalProperties",item}};
}
J text() { return Obj{{"type","string"},{"minLength",1}}; }
J one(List options) { return Obj{{"type","string"},{"enum",options}}; }
J make_schema() {
    auto signed_num=num(-1e9);
    auto driver=object({
        {"l2_mH",num()},{"r2_ohm",num()},{"ke_ohm_sqrt_s",num()},
        {"creep_beta",num()},{"creep_hz",num()},
        {"fs_hz",num()},{"sos",arr(arr(signed_num,6,6),1,64)},
        {"max_v_rms",num()},{"max_a_rms",num()},{"xmax_mm",num()},{"front",text()},{"back",text()},{"sd_cm2",num()},{"mmd_g",num()},
        {"cms_mm_N",num()},{"rms_Ns_m",num(0)},{"re_ohm",num()},{"le_mH",num(0)},
        {"bl_Tm",num(0)},{"volts",num(-10000,10000)},{"delay_ms",num(0)},
        {"filter",one({"none","lowpass2","highpass2","lowpass4","highpass4"})},{"cutoff_hz",num()}
    },{"front","back","sd_cm2","mmd_g","cms_mm_N","rms_Ns_m","bl_Tm"});
    auto duct=object({
        {"from",text()},{"to",text()},{"length_mm",num()},{"area_cm2",num()},
        {"end_cm2",num()},{"shape",one({"cylinder","conical","exponential"})},{"loss_Np_m",num(0)},
        {"sheet_Pa_s_m",num(0)},{"gap_mm",num(0.001)},{"loss_curve",arr(arr(num(0),2,2),2,512)}
    },{"from","to","length_mm","area_cm2"});
    auto outlet=object({{"area_cm2",num()},{"xyz_mm",arr(signed_num,3,3)}},{"area_cm2"});
    auto surface=object({
        {"box_mm",arr(num(),3,3)},{"divisions",integer(2,13)},
        {"vertices_mm",arr(arr(signed_num,3,3),4,6144)},
        {"triangles",arr(arr(integer(-1,6143),4,4),4,2048)},
        {"sources",arr(text(),1,64)}
    });
    auto complex_pair=arr(num(-1e50,1e50),2,2);
    auto boundary=object({
        {"sources",arr(text(),1,64)},{"probes",arr(text(),1,720)},{"volume_l",num(0)},
        {"samples",arr(object({{"hz",num()},{"z",arr(complex_pair,1,4096)},
                    {"h",arr(complex_pair,1,46080)}},{"hz","z","h"}),1,16384)}
    },{"sources","probes","samples"});
    auto goal=object({
        {"band_hz",arr(num(),2,2)},
        {"angle_offsets_db",arr(num(-300,300),1,720)},{"max_litres",num()},
        {"target_db",num(-300,300)},{"curve",arr(arr(signed_num,2,2),2,4096)},
        {"max_peak_mm",num()},{"max_duct_m_s",num()},{"max_w",num()},
        {"vary",Obj{{"type","object"},{"minProperties",1},{"maxProperties",16},
                    {"additionalProperties",arr(signed_num,2,2)}}},
        {"budget",integer(1,100000)},{"seed",integer(0,1000000)}
    });
    auto waveguide=object({
        {"wall_mm",arr(arr(num(0,100000),2,2),2,513)},
        {"modes",integer(1,28)},{"elements",integer(1,512)}
    },{"wall_mm"});
    auto root=object({
        {"horn",waveguide},{"piston_coupling",one({"independent","mutual"})},
        {"horn3d",object({
            {"sections_mm",arr(arr(signed_num,3,6),2,257)},{"cells",integer(2,48)},
            {"shell_mm",num(0,100000)},{"mount",one({"free","baffle"})},
            {"vertices_mm",arr(arr(signed_num,3,3),4,36864)},
            {"triangles",arr(arr(integer(-1,36863),4,4),4,12288)},
            {"volume_l",num(0)},{"trace",integer(0,1)},{"symmetry",integer(0,1)}
        })},
        {"name",text()},{"notes",text()},{"nodes",named(num(0),2,64)},
        {"leaks",named(num(0),0,64)},{"drivers",named(driver,1,128)},
        {"ducts",named(duct,0,254)},{"outlets",named(outlet,1,64)},
        {"air",object({{"rho",num()},{"c",num()}})},{"distance_m",num()},
        {"sweep",object({{"start_hz",num()},{"stop_hz",num()},{"points",integer(2,16384)}},
                      {"start_hz","stop_hz","points"})},
        {"points_mm",arr(arr(signed_num,3,3),1,720)},
        {"hz",arr(num(),1,16384)},{"angles_deg",arr(arr(num(-180,180),2,2),1,720)},
        {"goal",goal},{"boundary",boundary},{"bem",surface},{"threads",integer(1,32)}
    },{"nodes","drivers","outlets"}).object_items();
    root["$schema"]="https://json-schema.org/draft/2020-12/schema";
    root["title"]="Acusim speaker design. Node values are net litres. Outlet keys name nodes. See docs/design.md for cross-field rules.";
    return root;
}

// Run the very same structural schema that agents obtain via 'acusim schema'.
// Physics and cross-field checks are separate.
void check(const J& v,const J& s,const string& path) {
    auto fail=[&](string why){ throw std::invalid_argument(path+": "+why); };
    const auto& t=s["type"].string_value();
    if (t=="object") {
        if (!v.is_object()) fail("expected object");
        const int n=int(v.object_items().size());
        if (n<s["minProperties"].int_value() || (!s["maxProperties"].is_null() && n>s["maxProperties"].int_value()))
            fail("invalid number of entries");
        for (auto& key:s["required"].array_items())
            if (!v.object_items().count(key.string_value())) fail("missing "+key.string_value());
        for (auto& [k,value]:v.object_items()) {
            const auto& prop=s["properties"][k];
            const auto& sub=prop.is_null()?s["additionalProperties"]:prop;
            if (!sub.is_object()) fail("unknown key "+k);
            if (!s["propertyNames"].is_null() && (k.empty() ||
                k.find_first_not_of("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_-")!=string::npos))
                fail("bad ID "+k);
            check(value,sub,path+"."+k);
        }
    } else if (t=="array") {
        if (!v.is_array()) fail("expected array");
        int n=int(v.array_items().size());
        if (n<s["minItems"].int_value() || n>s["maxItems"].int_value()) fail("invalid array length");
        for(int i=0;i<n;++i) check(v[i],s["items"],path+"["+std::to_string(i)+"]");
    } else if (t=="string") {
        if (!v.is_string() || v.string_value().empty()) fail("expected nonempty string");
        const auto& opts=s["enum"].array_items();
        if (!opts.empty() && std::find(opts.begin(),opts.end(),v)==opts.end()) fail("expected one of "+s["enum"].dump());
    } else {
        const double x=v.number_value();
        if (!v.is_number() || !std::isfinite(x) || (t=="integer" && std::floor(x)!=x) ||
            x<s["minimum"].number_value() || x>s["maximum"].number_value())
            fail("expected "+t+" in ["+s["minimum"].dump()+", "+s["maximum"].dump()+"]");
    }
}
}
J schema() { static auto s=make_schema(); return s; }
void validate_structure(const J& input) { check(input,schema(),"design"); }
J parse(const string& raw) {
    string err;
    if(raw.find(char(0))!=string::npos) throw std::invalid_argument("NUL in JSON");
    J result=J::parse(raw,err);
    if (!err.empty()) throw std::invalid_argument("JSON: "+err);
    return result;
}
}
