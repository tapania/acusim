#include "study.hpp"
#include <numbers>
#include <stdexcept>

namespace acusim {
namespace {
constexpr double pi = std::numbers::pi;
constexpr double rad = pi / 180;
constexpr double silence = 4e-40; // −300 dB re 20 µPa, squared
using Values = std::vector<double>;
using Indices = std::vector<size_t>;

void require(bool ok, const string& error) {
    if (!ok) throw std::invalid_argument("polar: " + error);
}
double level(double p2) {
    return 10 * std::log10(std::max(silence, p2) / 4e-10);
}
J difference(double a, double b) {
    if (a <= silence || b <= silence) return {};
    return level(a) - level(b);
}

// Integrate over z = cos(theta) and bearing around the forward (+z) axis.
// Use even orders so a baffled piston has exactly half of the integration
// weight in front, with no samples on the discontinuity at the baffle.
struct Sphere {
    size_t start = 0;
    Values weights;

    void append(Project& p, int n) {
        start = p.angles.size();
        for (int i = 0; i < n/2; ++i) {
            double z = std::cos(pi * (i + .75) / (n + .5)), derivative = 0;
            for (int it = 0; it < 24; ++it) {
                double a = 1, b = z;
                for (int k = 2; k <= n; ++k) {
                    double y = ((2*k-1)*z*b - (k-1)*a)/k;
                    a = b;
                    b = y;
                }
                derivative = n*(a - z*b)/(1 - z*z);
                if (std::abs(b/derivative) < 1e-15) break;
                z -= b/derivative;
            }
            double r = std::sqrt(1 - z*z);
            double weight = 1 / ((1 - z*z)*derivative*derivative*(2*n));
            for (int j = 0; j < 2*n; ++j) {
                double bearing = (j + .5)*pi/n;
                double x = r*std::cos(bearing);
                double el = std::asin(r*std::sin(bearing))/rad;
                for (double uz : {z, -z}) {
                    p.angles.push_back({std::atan2(x, uz)/rad, el});
                    weights.push_back(weight);
                }
            }
        }
    }

    double mean(const Values& energy) const {
        double total = 0;
        for (size_t i = 0; i < weights.size(); ++i)
            total += weights[i]*energy[start+i];
        return total;
    }
};

// Signed great-circle cuts. Both endpoints name the same rear direction.
struct Grid {
    int step, half;
    std::vector<int> angles;
    Indices h, v;
    Sphere fine, coarse;

    Grid(Project& p, int step_deg, int order, const J& opt)
        : step(step_deg), half(180/step) {
        for (int a = -180; a <= 180; a += step) angles.push_back(a);
        require(angles.size()*p.hz.size() <= 500000, "split the sweep or increase step_deg");
        if (!p.external.empty()) {
            auto map_probes = [&](const string& key, Indices& target) {
                auto& names = opt[key].array_items();
                require(names.size() == angles.size(), key + " needs one probe ID per signed angle from -180 to +180");
                for (auto& name : names) {
                    auto it = std::find(p.probes.begin(), p.probes.end(), name.string_value());
                    require(it != p.probes.end(), "unknown imported probe in " + key);
                    target.push_back(it - p.probes.begin());
                }
            };
            map_probes("horizontal_probes", h);
            map_probes("vertical_probes", v);
            require(h.front() == v.front() && h.front() == h.back() && h.front() == v.back()
                    && h[half] == v[half], "both cuts must share the front and rear probe IDs");
            return;
        }

        // Reuse a single acoustic factorization for the two cuts and both
        // integration grids. Observation points of the original job do not
        // change its source motion or boundary loads.
        p.angles.clear();
        p.points.clear();
        p.probes.clear();
        auto add = [&](double az, double el) {
            p.angles.push_back({az, el});
            return p.angles.size()-1;
        };
        for (int a : angles) {
            h.push_back(a == 180 ? h.front() : add(a, 0));
            if (a == 0 || std::abs(a) == 180) v.push_back(h.back());
            else if (std::abs(a) <= 90) v.push_back(add(0, a));
            else v.push_back(add(180, std::copysign(180 - std::abs(a), a)));
        }
        fine.append(p, order);
        coarse.append(p, order/2);
    }

    // Only the two principal planes are known in the imported case. Divide
    // each spherical ring among the four measured bearings. Polar caps count
    // once, as all four directions there are identical.
    double planes(const Values& energy, int stride) const {
        double integrated = 0;
        for (int i = 0; i <= half; i += stride) {
            double low = std::max(0., (i - .5*stride)*step);
            double high = std::min(180., (i + .5*stride)*step);
            double weight = (std::cos(low*rad) - std::cos(high*rad))/2;
            integrated += weight*.25*(energy[h[half-i]] + energy[h[half+i]]
                                     + energy[v[half-i]] + energy[v[half+i]]);
        }
        return integrated;
    }

    // First crossings going each way from the front. Traverse a full circle
    // in case an asymmetric main lobe wraps around the rear seam.
    double width(const Values& db, double drop, bool baffled) const {
        double cutoff = db[half] - drop;
        auto edge = [&](int sign) {
            double last = db[half];
            for (int k = 1; k <= 2*half; ++k) {
                double next = db[(3*half + sign*k) % (2*half)];
                if (next <= cutoff) {
                    if (baffled && (k-1)*step == 90) return 90.;
                    return step*(k-1 + (last-cutoff)/(last-next));
                }
                last = next;
            }
            return 180.;
        };
        return edge(-1) + edge(1);
    }

    void cut(Obj& result, const string& label, const Values& energy, const Indices& indices,
             double drop, bool baffled) const {
        Values absolute, relative;
        for (size_t i : indices) absolute.push_back(level(energy[i]));
        auto& norm = result[label + "_norm_db"];
        auto& beam = result[label + "_beamwidth_deg"];
        if (energy[indices[half]] > silence) {
            for (double value : absolute) relative.push_back(value - absolute[half]);
            norm = std::move(relative);
            beam = width(absolute, drop, baffled);
        }
        result[label + "_db"] = std::move(absolute);
    }

    Obj analyze(double hz, const Values& energy, double drop, bool baffled,
                double watts_per_pa2, double& max_delta) const {
        auto mean = [&](const Indices& positions, std::initializer_list<int> degrees) {
            double sum = 0;
            for (int a : degrees) sum += energy[positions[half+a/step]];
            return sum/degrees.size();
        };
        double axis = energy[h[half]];
        double front = mean(h, {-30,-20,-10,0,10,20,30});
        double window = (7*front + 2*mean(v, {-10,10}))/9;
        double side = mean(h, {-80,-70,-60,-50,-40,40,50,60,70,80});
        double rear = mean(h, {-90,90,180});
        double floor = mean(v, {-20,-30,-40});
        double ceiling = mean(v, {40,50,60});
        double early = (front + side + rear + floor + ceiling)/5;
        double hv = planes(energy, 1);
        bool imported = fine.weights.empty();
        double power = imported ? hv : fine.mean(energy);
        double check = imported ? planes(energy, 2) : coarse.mean(energy);
        double delta = std::abs(level(power) - level(check));
        max_delta = std::max(max_delta, delta);
        double pir = .12*window + .44*early + .44*power;
        double watts = watts_per_pa2 * power;
        if (!std::isfinite(watts) || !std::isfinite(pir) || !std::isfinite(check))
            throw std::runtime_error("polar: non-finite integrated level");
        Obj result{{"hz",hz}, {"on_axis_db",level(axis)},
                   {"front_to_back_db",difference(axis,energy[h.front()])},
                   {"listening_window_db",level(window)}, {"early_reflections_db",level(early)},
                   {"reflections_db",Obj{{"front_wall",level(front)}, {"side_walls",level(side)},
                                         {"rear_wall",level(rear)}, {"floor",level(floor)},
                                         {"ceiling",level(ceiling)}}},
                   {"sound_power_db",level(power)}, {"two_plane_db",level(hv)},
                   {"sound_power_w",watts_per_pa2 > 0 ? J(watts) : J()},
                   {"power_delta_db",delta}, {"axial_di_db",difference(axis,power)},
                   {"spdi_db",difference(window,power)}, {"erdi_db",difference(window,early)},
                   {"predicted_in_room_db",level(pir)}};
        cut(result, "horizontal", energy, h, drop, baffled);
        cut(result, "vertical", energy, v, drop, baffled);
        return result;
    }
};

double option(const J& opt, const string& name, double fallback) {
    if (!opt.object_items().count(name)) return fallback;
    require(opt[name].is_number(), "expected number for " + name);
    return opt[name].number_value();
}
}

J polar(const J& job) {
    bool wrapped = job.object_items().count("design");
    J opt = wrapped ? job : J();
    for (auto& [k, _] : opt.object_items())
        require(k=="design" || k=="step_deg" || k=="sphere_order" || k=="beam_drop_db" ||
                k=="horizontal_probes" || k=="vertical_probes" || k=="probe_distance_m" ||
                k=="crossover", "unknown option " + k);
    double step = option(opt, "step_deg", 5);
    require(step==1 || step==2 || step==5 || step==10, "step_deg must be 1, 2, 5 or 10");
    double drop = option(opt, "beam_drop_db", 6);
    require(drop>=.01 && drop<=60, "beam_drop_db must be between 0.01 and 60");
    double order = option(opt, "sphere_order", 12);
    require(order>=4 && order<=48 && std::fmod(order,4)==0, "sphere_order must be a multiple of 4 from 4 to 48");

    bool with_crossover = opt.object_items().count("crossover");
    if (with_crossover) {
        const auto& circuit = opt["crossover"];
        require(circuit.is_object() && !circuit.object_items().contains("design"),
                "provide crossover options without a nested design");
        require(!circuit.object_items().contains("vary"), "polar needs fixed crossover options from search.job");
    }
    auto p = compile(wrapped ? job["design"] : job);
    bool imported = !p.external.empty(), baffled = !p.mesh && !imported && (!p.spatial || p.spatial->baffled);
    double distance = p.distance;
    if (imported) {
        require(!opt.object_items().count("sphere_order"), "sphere_order requires a generated field");
        distance = option(opt, "probe_distance_m", 0);
        if (opt.object_items().count("probe_distance_m"))
            require(distance>0 && distance<=1e9, "probe_distance_m must be positive and at most 1e9");
        p.warnings.push_back("Two-plane power estimate. Unsampled diagonal lobes can change power and directivity. "
                             "For finite-range inputs treat all spatial metrics as proxies.");
    } else {
        for (auto k : {"horizontal_probes","vertical_probes","probe_distance_m"})
            require(!opt.object_items().count(k), string(k) + " is only for imported boundary data");
        if (baffled)
            p.warnings.push_back("Infinite baffle sets the rear hemisphere to zero. Use BEM to estimate rear rejection.");
    }
    Grid grid(p, int(step), int(order), opt);
    Study study(p);
    if (p.mesh && study.metadata.at("elements_per_shortest_wavelength").number_value()<6)
        p.warnings.push_back("Fewer than six elements per shortest wavelength. Refine the mesh.");

    std::vector<std::vector<Complex>> passive;
    if (with_crossover) {
        passive = crossover_flows(study, opt["crossover"]);
        p.warnings.push_back("Passive crossover drive replaces individual driver voltages, delays and filters.");
    }
    Network network(p.model);
    Sample sample;
    Values energy(p.angles.size());
    List rows;
    rows.reserve(p.hz.size());
    double max_delta = 0;
    bool null_axis = false, power_warning=false;
    double scale = 4*pi*distance*distance/(p.model.air.rho*p.model.air.c);
    for (size_t k = 0; k < p.hz.size(); ++k) {
        auto& basis = study.at(k);
        if (passive.empty()) {
            if (basis.load.empty()) network.solve(p.hz[k], sample);
            else network.solve_loaded(p.hz[k], sample, basis.load);
        }
        auto& flow = passive.empty() ? sample.flow : passive.at(k);
        if (basis.field.size() != flow.size()*energy.size())
            throw std::runtime_error("polar: acoustic transfer dimensions disagree");
        for (size_t a = 0; a < energy.size(); ++a) {
            Complex pressure{};
            for (size_t i = 0; i < flow.size(); ++i)
                pressure += basis.field[a*flow.size()+i]*flow[i];
            energy[a] = std::norm(pressure);
            if (!std::isfinite(energy[a])) throw std::runtime_error("polar: non-finite pressure");
        }
        null_axis |= energy[grid.h[grid.half]] <= silence;
        auto row=grid.analyze(p.hz[k], energy, drop, baffled, scale, max_delta);
        if(p.spatial) {
            double input_watts=basis.load[0].real()*std::norm(flow[0]);
            row["throat_power_w"]=input_watts;
            if(input_watts>0) {
                double mismatch=row["sound_power_w"].number_value()/input_watts-1;
                row["power_error_fraction"]=mismatch;
                power_warning|=std::abs(mismatch)>.05;
            } else power_warning|=input_watts<0;
        }
        rows.emplace_back(std::move(row));
    }
    if(power_warning) p.warnings.push_back("Throat and radiated power differ by over 5% or input power is negative. Refine the mesh and angular quadrature.");
    if (max_delta > .25)
        p.warnings.push_back(imported ? "Coarser angular cuts shift power by over 0.25 dB. Use finer cuts."
                                      : "Coarser quadrature shifts power by over 0.25 dB. Increase sphere_order.");
    if (null_axis)
        p.warnings.push_back("Silent axis at some frequencies. Normalized cuts and beamwidths there are undefined.");
    Obj out{{"angles_deg",grid.angles}, {"step_deg",step}, {"beam_drop_db",drop},
            {"distance_m",distance ? J(distance) : J()},
            {"radiation",imported ? "imported" : p.spatial ? "horn3d" : p.waveguide ? "axisymmetric_horn" : (baffled ? "baffled_pistons" : "bem")},
            {"drive",with_crossover ? "crossover" : "individual"},
            {"power_method",imported ? "two_plane" : "gauss_legendre"},
            {"max_power_delta_db",max_delta}, {"warnings",p.warnings}, {"samples",std::move(rows)}};
    if (!imported) {
        out["sphere_order"] = order;
        out["sphere_points"] = int(grid.fine.weights.size());
    }
    if (p.mesh) out["mesh"] = study.metadata;
    if(p.horn_area) out["horn"]=study.metadata;
    return out;
}
}
