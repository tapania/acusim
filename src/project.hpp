#pragma once
#include "acusim/model.hpp"
#include "acusim/bem.hpp"
#include "acusim/horn.hpp"
#include "acusim/horn3d.hpp"
#include "json11.hpp"
#include <string>
#include <map>
#include <functional>
#include <optional>

namespace acusim {
using J=json11::Json;
using Obj=J::object;
using List=J::array;
using std::string;

struct Knob {
    string path;
    double initial, low, high;
    std::function<void(Model&,double)> apply;
};
struct Radiation {
    std::vector<Complex> load, field; // Pa per m^3/s
    std::vector<Complex> mouth, surface;
    double power_error=0;
};
struct Project {
    Model model;
    std::vector<string> nodes, drivers, outlets, ducts;
    std::vector<double> hz, target, offsets, xmax, vmax, imax;
    std::vector<std::array<double,2>> angles;
    std::vector<Knob> knobs;
    std::optional<bem::Mesh> mesh;
    std::optional<horn::Profile> waveguide;
    std::optional<horn3d::Geometry> spatial;
    double horn_area=0;
    bool trace=false, mutual=false;
    Obj geometry;
    size_t workspace_bytes=0;
    void describe(const bem::Basis&);
    void describe(const horn::Geometry&);
    void describe(const horn3d::Info&);
    void add_geometry(Obj& result) const;
    const char* radiation_name() const;
    bool baffled() const { return !mesh && external.empty() && (!spatial || spatial->baffled); }
    std::vector<string> warnings,probes;
    std::vector<bem::Vec3> points;
    std::vector<Radiation> external;
    double external_litres=0;
    size_t band_begin=0,band_end=0;
    double distance=1, excursion=0, speed=0, power=0, litres=0;
    int budget=128, seed=0, threads=1;
};

J impulse(const J& input);
J room(const J& input);
J polar(const J& input);
J crossover(const J& input);
J analyze(const J& input);
J tolerance(const J& input);
J schema();
void validate_structure(const J&);
J parse(const string& raw);
Project compile(const J& input,bool variations=false);
J tuned(const J& input,const std::vector<Knob>& knobs,const std::vector<double>& values);
J run(const string& action,const J& input,bool summary=false);
string execute(const string& action,const string& raw,bool summary=false,bool csv=false);
}
