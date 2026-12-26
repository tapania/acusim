#pragma once
#include "acusim/model.hpp"
#include "acusim/bem.hpp"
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
struct Project {
    Model model;
    std::vector<string> nodes, drivers, outlets, ducts;
    std::vector<double> hz, target, offsets, xmax;
    std::vector<std::array<double,2>> angles;
    std::vector<Knob> knobs;
    std::optional<bem::Mesh> mesh;
    std::vector<string> warnings;
    double distance=1, excursion=0, speed=0, power=0, litres=0;
    int budget=128, seed=0, threads=1;
};

J schema();
void validate_structure(const J&);
J parse(const string& raw);
Project compile(const J& input);
J tuned(const J& input,const std::vector<Knob>& knobs,const std::vector<double>& values);
J run(const string& action,const J& input,bool summary=false);
string execute(const string& action,const string& raw,bool summary=false,bool csv=false);
}
