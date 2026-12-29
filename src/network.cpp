#include "acusim/network.hpp"
#include "acusim/physics.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>

namespace acusim {
namespace {

using C = Complex;
using Mask = std::uint64_t;
constexpr int max_nodes = 64;
constexpr double tau = 2 * std::numbers::pi;
constexpr C j(0, 1);

bool positive(double x) { return x > 0 && std::isfinite(x); }
bool nonnegative(double x) { return x >= 0 && std::isfinite(x); }
bool finite(C x) { return std::isfinite(x.real()) && std::isfinite(x.imag()); }
double size1(C x) { return std::abs(x.real()) + std::abs(x.imag()); }

void validate_model(const Model& m) {
    auto node = [&](int n) { return n >= 0 && std::size_t(n) < m.nodes.size(); };
    if (m.nodes.empty() || m.nodes.size() > max_nodes ||
        m.ducts.size() + m.drivers.size() + m.outlets.size() > 256)
        throw std::invalid_argument("require 1..64 nodes and <=256 drivers, ducts and outlets combined");
    if (!positive(m.air.c) || !positive(m.air.rho))
        throw std::invalid_argument("invalid air properties");
    for (auto& n : m.nodes)
        if (!nonnegative(n.volume) || !nonnegative(n.leakage))
            throw std::invalid_argument("invalid node volume or leakage");
    for (auto& d : m.ducts) {
        if (!node(d.from) || !node(d.to) || d.from == d.to || !positive(d.area) ||
            !positive(d.end_area) || !positive(d.length) || !nonnegative(d.loss) || !nonnegative(d.sheet))
            throw std::invalid_argument("invalid duct or endpoints");
        if (!nonnegative(d.gap) || (d.gap && d.shape!=Shape::cylinder))
            throw std::invalid_argument("slit gap requires a uniform cross section");
        double last=0;
        if (d.loss_curve.size()==1) throw std::invalid_argument("loss curve needs two or more samples");
        for (auto [hz,loss]:d.loss_curve) {
            if (!positive(hz) || hz<=last || !nonnegative(loss))
                throw std::invalid_argument("loss curve requires increasing positive Hz and nonnegative Np/m");
            last=hz;
        }
    }
    for (auto& d : m.drivers) {
        if (!node(d.front) || !node(d.back) || d.front == d.back || !positive(d.area) ||
            !positive(d.mass) || !positive(d.compliance) || !nonnegative(d.damping) ||
            !nonnegative(d.bl) || (d.bl != 0 && !positive(d.re)) || !nonnegative(d.le) ||
            !nonnegative(d.l2) || !nonnegative(d.r2) ||
            ((d.l2==0)!=(d.r2==0)) || (d.bl==0 && d.l2!=0) ||
            !nonnegative(d.ke) || (d.ke!=0 && d.l2==0) ||
            !nonnegative(d.creep_beta) || !nonnegative(d.creep_hz) ||
            ((d.creep_beta==0)!=(d.creep_hz==0)) ||
            !std::isfinite(d.drive.volts) || !std::isfinite(d.drive.delay) ||
            (d.drive.filter != Filter::none && !positive(d.drive.cutoff)))
            throw std::invalid_argument("invalid driver, filter or endpoints");
        if(!d.drive.sos.empty() && (!positive(d.drive.fs) || d.drive.filter!=Filter::none || !d.bl))
            throw std::invalid_argument("digital SOS requires an active driver, sample rate and no analog filter");
        for(auto& b:d.drive.sos) {
            // Second-order Jury stability test for z^2 + a1*z + a2.
            if(!std::all_of(b.begin(),b.end(),[](double x){return std::isfinite(x);}) ||
               b[3]!=1 || std::abs(b[5])>=1 || std::abs(b[4])>=1+b[5])
                throw std::invalid_argument("unstable or unnormalized SOS section");
        }
    }
    for (auto& o : m.outlets)
        if (!node(o.node) || !positive(o.area) || !std::isfinite(o.x) ||
            !std::isfinite(o.y) || !std::isfinite(o.z))
            throw std::invalid_argument("invalid outlet");

    // A group of ideal junctions connected only by pistons has no absolute
    // pressure reference. A roundoff-sized pivot could mask this singularity.
    Mask anchored = 0;
    auto bit = [](int i) { return Mask(1) << i; };
    for (int i = 0; i < int(m.nodes.size()); ++i)
        if (m.nodes[i].volume > 0 || m.nodes[i].leakage > 0) anchored |= bit(i);
    for (auto& o : m.outlets) anchored |= bit(o.node);
    for (auto& d : m.ducts) anchored |= bit(d.from) | bit(d.to);
    Mask last;
    do {
        last = anchored;
        for (auto& d : m.drivers) {
            Mask pair = bit(d.front) | bit(d.back);
            if (pair & anchored) anchored |= pair;
        }
    } while (last != anchored);
    if (std::size_t(std::popcount(anchored)) != m.nodes.size())
        throw std::invalid_argument("floating pressure node " + std::to_string(std::countr_zero(~anchored)) +
                                    " needs a chamber, duct, leakage or outlet");
}

// Symbolic minimum-degree elimination. Number each diagonal by its node
// and each undirected edge once, including fill edges created by a pivot.
// The numeric sweep touches only these slots. No index searches in the loop.
struct Plan {
    struct Pivot { int node, first, count, scatter; };
    struct Edge { int node, slot; };
    std::vector<Pivot> order;
    std::vector<Edge> edges;
    std::vector<int> updates, driver_slot, duct_slot;
    std::vector<C> values;

    explicit Plan(const Model& m) {
        const int n = int(m.nodes.size());
        Mask adj[max_nodes]{};
        auto bit = [](int i) { return Mask(1) << i; };
        auto connect = [&](int a, int b) { adj[a] |= bit(b); adj[b] |= bit(a); };
        for (auto& d : m.drivers) connect(d.front, d.back);
        for (auto& d : m.ducts) connect(d.from, d.to);
        int next = n;
        int slot[max_nodes][max_nodes];
        for (int i = 0; i < n; ++i) slot[i][i] = i;
        Mask active = ~Mask(0) >> (max_nodes - n);
        for (; active;) {
            int pivot = std::countr_zero(active);
            for (Mask k = active; k; k &= k - 1) {
                int i = std::countr_zero(k);
                if (std::popcount(adj[i]) < std::popcount(adj[pivot])) pivot = i;
            }
            active &= ~bit(pivot);
            Mask neighbors = adj[pivot];
            order.push_back({pivot, int(edges.size()), std::popcount(neighbors), 0});
            for (Mask k = neighbors; k; k &= k - 1) {
                int i = std::countr_zero(k);
                adj[i] = (adj[i] | neighbors) & active & ~bit(i);
                slot[i][pivot] = slot[pivot][i] = next;
                edges.push_back({i, next++});
            }
        }
        for (auto& p : order) {
            p.scatter = int(updates.size());
            for (int i = p.first; i < p.first + p.count; ++i)
                for (int k = i; k < p.first + p.count; ++k)
                    updates.push_back(slot[edges[i].node][edges[k].node]);
        }
        for (auto& d : m.drivers) driver_slot.push_back(slot[d.front][d.back]);
        for (auto& d : m.ducts) duct_slot.push_back(slot[d.from][d.to]);
        values.resize(next);
    }

    // Complex symmetric, NOT Hermitian. Store the scaled row in place.
    bool solve(std::vector<C>& rhs) {
        for (auto p : order) {
            C diag = values[p.node];
            if (!(size1(diag) > 0)) return false;
            C inv = 1. / diag;
            C r = rhs[p.node] *= inv;
            int dest = p.scatter;
            for (int i = p.first; i < p.first + p.count; ++i) {
                auto e = edges[i];
                C a = values[e.slot], factor = inv * a;
                if (size1(factor) > 1e6) return false;
                rhs[e.node] -= a * r;
                for (int k = i; k < p.first + p.count; ++k)
                    values[updates[dest++]] -= factor * values[edges[k].slot];
                values[e.slot] = factor;
            }
        }
        for (auto it = order.rbegin(); it != order.rend(); ++it) {
            C& v = rhs[it->node];
            for (int i = it->first; i < it->first + it->count; ++i)
                v -= values[edges[i].slot] * rhs[edges[i].node];
            if (!finite(v)) return false;
        }
        return true;
    }
};

// Dense augmented system used for validation, custom loads and resonances.
// Row normalization after a change of units keeps pressure, velocity and
// current columns comparable for pivot selection.
struct Dense {
    int n = 0;
    std::vector<C> data;
    std::vector<double> units;
    C& at(int r, int c) { return data[r*(n+1) + c]; }
    C& result(int i) { return at(i, n); }
    void reset(int count) {
        n = count;
        data.assign(n*(n+1), C{});
        units.assign(n, 1.);
    }

    bool solve() {
        for (int i = 0; i < n; ++i) {
            double scale = 0;
            for (int k = 0; k < n; ++k)
                scale = std::max(scale, size1(at(i,k) *= units[k]));
            if (!positive(scale)) return false;
            for (int k = 0; k <= n; ++k) at(i,k) /= scale;
        }
        for (int i = 0; i < n; ++i) {
            int p = i;
            for (int r = i+1; r < n; ++r)
                if (size1(at(r,i)) > size1(at(p,i))) p = r;
            if (!(size1(at(p,i)) > 1e-14)) return false;
            if (i != p)
                for (int k = i; k <= n; ++k) std::swap(at(p,k),at(i,k));
            C inv = 1. / at(i,i);
            for (int r = i+1; r < n; ++r) {
                if (at(r,i) == C{}) continue;
                C factor = at(r,i)*inv;
                for (int k = i+1; k <= n; ++k) at(r,k) -= factor*at(i,k);
            }
        }
        for (int i = n-1; i >= 0; --i) {
            for (int k = i+1; k < n; ++k) result(i) -= at(i,k)*result(k);
            result(i) /= at(i,i);
            if (!finite(result(i))) return false;
        }
        for (int i = 0; i < n; ++i) result(i) *= units[i];
        return true;
    }
};
} // namespace

struct Network::Impl {
    Model m;
    Plan plan;
    Dense dense;
    bool reference = false;
    struct Motor { C ze, zm, volts, free_v, mobility; };
    std::vector<Motor> motors;
    std::vector<physics::Matrix> ducts;
    std::vector<C> shunt, loads;

    explicit Impl(const Model& model) :
        m(model), plan(m), motors(m.drivers.size()), ducts(m.ducts.size()),
        shunt(m.nodes.size()), loads(m.outlets.size()) {}

    void prepare(double hz, Sample& out, bool custom) {
        if (!positive(hz) || !positive(tau*hz))
            throw std::invalid_argument("frequency must be finite and positive");
        out.pressure.resize(shunt.size());
        out.velocity.resize(motors.size());
        out.current.resize(motors.size());
        out.flow.resize(loads.size());
        out.duct_in.resize(ducts.size());
        out.duct_out.resize(ducts.size());
        C s = j*(tau*hz);
        C y = s / (m.air.rho*m.air.c*m.air.c);
        for (std::size_t i = 0; i < shunt.size(); ++i)
            shunt[i] = m.nodes[i].leakage + y*m.nodes[i].volume;
        for (std::size_t i = 0; i < motors.size(); ++i) {
            auto& d = m.drivers[i];
            auto& t = motors[i];
            if(!d.drive.sos.empty() && hz>=d.drive.fs/2)
                throw std::invalid_argument("frequency must be below Nyquist");
            C spring = s*d.compliance;
            if (d.creep_beta>0)
                spring *= 1. + d.creep_beta*std::log(C(1.,-d.creep_hz/hz));
            t.zm = d.damping + s*d.mass + 1./spring;
            t.ze = d.bl == 0 ? C(1.) : d.re + s*d.le;
            if (d.ke>0)
                t.ze += 1./(1./d.r2 + 1./(s*d.l2) + 1./(d.ke*std::sqrt(s)));
            else if (d.l2>0) t.ze += d.r2*(s*d.l2)/(d.r2+s*d.l2);
            t.volts = d.bl == 0 ? C{} : physics::voltage(d.drive, hz);
        }
        for (std::size_t i = 0; i < ducts.size(); ++i)
            ducts[i] = physics::transfer(m.ducts[i], hz, m.air);
        if (!custom)
            for (std::size_t i = 0; i < loads.size(); ++i)
                loads[i] = physics::radiation(m.outlets[i].area, hz, m.air);
    }

    bool fast(Sample& out) {
        auto& a = plan.values;
        std::copy(shunt.begin(), shunt.end(), a.begin());
        std::fill(a.begin()+shunt.size(), a.end(), C{});
        auto& p = out.pressure;
        std::fill(p.begin(), p.end(), C{});
        for (std::size_t i = 0; i < loads.size(); ++i) {
            out.flow[i] = 1. / loads[i];
            a[m.outlets[i].node] += out.flow[i];
        }
        for (std::size_t i = 0; i < motors.size(); ++i) {
            auto& d = m.drivers[i];
            auto& t = motors[i];
            C det = t.zm*t.ze + d.bl*d.bl;
            if (size1(det) < 1e-12) return false;
            C inv = 1. / det;
            t.free_v = d.bl*t.volts*inv;
            t.mobility = d.area*t.ze*inv;
            C y = d.area*t.mobility, q = d.area*t.free_v;
            a[d.front] += y;
            a[d.back] += y;
            a[plan.driver_slot[i]] -= y;
            p[d.front] += q;
            p[d.back] -= q;
        }
        for (std::size_t i = 0; i < ducts.size(); ++i) {
            auto& d = m.ducts[i];
            auto& t = ducts[i];
            if (size1(t.B)*d.area < 1e-6*m.air.rho*m.air.c) return false;
            C y = 1. / t.B;
            out.duct_out[i] = y;
            a[d.from] += t.D*y;
            a[d.to] += t.A*y;
            a[plan.duct_slot[i]] -= y;
        }
        if (!plan.solve(p)) return false;
        for (std::size_t i = 0; i < loads.size(); ++i)
            out.flow[i] *= p[m.outlets[i].node];
        for (std::size_t i = 0; i < motors.size(); ++i) {
            auto& d = m.drivers[i];
            auto& t = motors[i];
            out.velocity[i] = t.free_v - t.mobility*(p[d.front]-p[d.back]);
            out.current[i] = (t.volts - d.bl*out.velocity[i])/t.ze;
        }
        for (std::size_t i = 0; i < ducts.size(); ++i) {
            auto& d = m.ducts[i];
            auto& t = ducts[i];
            out.duct_out[i] *= p[d.from] - t.A*p[d.to];
            out.duct_in[i] = t.C*p[d.to] + t.D*out.duct_out[i];
        }
        return true;
    }

    bool full(Sample& out, const C* z) {
        const int nv = int(shunt.size()), ni = nv + int(motors.size());
        const int nq = ni + int(motors.size()), nu = nq + int(ducts.size());
        const int no = int(loads.size());
        auto& a = dense;
        a.reset(nu + no);
        for (int i = 0; i < nv; ++i) a.at(i,i) = shunt[i];
        for (int i = 0; i < ni-nv; ++i) {
            auto& d = m.drivers[i];
            auto& t = motors[i];
            int v = nv+i, b = ni+i;
            a.units[v] = a.units[b] = 0.01;
            a.at(d.front,v) = -d.area;
            a.at(d.back,v) = d.area;
            a.at(v,d.front) = d.area;
            a.at(v,d.back) = -d.area;
            a.at(v,v) = t.zm;
            a.at(v,b) = -d.bl;
            a.at(b,v) = d.bl;
            a.at(b,b) = t.ze;
            a.result(b) = t.volts;
        }
        for (int i = 0; i < nu-nq; ++i) {
            auto& d = m.ducts[i];
            auto& t = ducts[i];
            int q = nq+i;
            a.units[q] = 1e-5;
            a.at(d.from,d.to) += t.C;
            a.at(d.from,q) = t.D;
            a.at(d.to,q) = -1.;
            a.at(q,d.from) = 1.;
            a.at(q,d.to) = -t.A;
            a.at(q,q) = -t.B;
        }
        for (int i = 0; i < no; ++i) {
            int u = nu+i, n = m.outlets[i].node;
            a.units[u] = 1e-5;
            a.at(n,u) = 1.;
            a.at(u,n) = 1.;
            if (z) {
                for (int k = 0; k < no; ++k) a.at(u,nu+k) = -z[i*no+k];
            } else a.at(u,u) = -loads[i];
        }
        if (!a.solve()) return false;
        for (int i = 0; i < nv; ++i) out.pressure[i] = a.result(i);
        for (int i = 0; i < ni-nv; ++i) {
            out.velocity[i] = a.result(nv+i);
            out.current[i] = a.result(ni+i);
        }
        for (int i = 0; i < nu-nq; ++i) {
            out.duct_out[i] = a.result(nq+i);
            out.duct_in[i] = ducts[i].C*out.pressure[m.ducts[i].to] + ducts[i].D*out.duct_out[i];
        }
        for (int i = 0; i < no; ++i) out.flow[i] = a.result(nu+i);
        return true;
    }

    // Verify against the original component equations. Each balance has its
    // own scale. A tiny dimensioned floor allows exact nulls at antiresonances.
    bool check(const Sample& out, const C* z) const {
        constexpr double tol = 1e-9;
        auto& p = out.pressure;
        C residual[max_nodes];
        double scale[max_nodes];
        for (std::size_t i = 0; i < shunt.size(); ++i) {
            residual[i] = p[i]*shunt[i];
            scale[i] = size1(residual[i]);
        }
        for (std::size_t i = 0; i < motors.size(); ++i) {
            auto& d = m.drivers[i];
            auto& t = motors[i];
            C q = d.area*out.velocity[i];
            residual[d.front] -= q;
            residual[d.back] += q;
            scale[d.front] += size1(q);
            scale[d.back] += size1(q);
            C a = t.zm*out.velocity[i], b = d.bl*out.current[i];
            C c = d.area*p[d.front], e = d.area*p[d.back];
            if (!(size1(a+c-e-b) <= 1e-12+tol*(size1(a)+size1(b)+size1(c)+size1(e))))
                return false;
            C u = t.ze*out.current[i], v = d.bl*out.velocity[i];
            if (!(size1(u+v-t.volts) <= 1e-12+tol*(size1(u)+size1(v)+size1(t.volts))))
                return false;
        }
        for (std::size_t i = 0; i < ducts.size(); ++i) {
            auto& d = m.ducts[i];
            auto& t = ducts[i];
            residual[d.from] += out.duct_in[i];
            residual[d.to] -= out.duct_out[i];
            scale[d.from] += size1(out.duct_in[i]);
            scale[d.to] += size1(out.duct_out[i]);
            C a = p[d.from], b = t.A*p[d.to], c = t.B*out.duct_out[i];
            if (!(size1(a-b-c) <= 1e-10+tol*(size1(a)+size1(b)+size1(c)))) return false;
        }
        for (std::size_t i = 0; i < loads.size(); ++i) {
            int n = m.outlets[i].node;
            residual[n] += out.flow[i];
            scale[n] += size1(out.flow[i]);
            C err = p[n];
            double bound = size1(p[n]);
            if (z) {
                for (std::size_t k = 0; k < loads.size(); ++k) {
                    C term = z[i*loads.size()+k]*out.flow[k];
                    err -= term;
                    bound += size1(term);
                }
            } else {
                C term = loads[i]*out.flow[i];
                err -= term;
                bound += size1(term);
            }
            if (!(size1(err) <= 1e-10+tol*bound)) return false;
        }
        for (std::size_t i = 0; i < shunt.size(); ++i)
            if (!(size1(residual[i]) <= 1e-14+tol*scale[i])) return false;
        return true;
    }

    void run(double hz, Sample& out, bool force, const C* z) {
        prepare(hz, out, z != nullptr);
        reference = force || !fast(out) || !check(out, nullptr);
        if (reference && !(full(out, z) && check(out, z)))
            throw std::runtime_error("singular or ill-conditioned acoustic network at " +
                                     std::to_string(hz) + " Hz");
    }
};

Network::Network(const Model& m) {
    validate_model(m);
    impl_ = std::make_unique<Impl>(m);
}
Network::~Network() = default;
Network::Network(Network&&) noexcept = default;
Network& Network::operator=(Network&&) noexcept = default;
void Network::retune(const Model& m) {
    const auto& prev = impl_->m;
    auto match = [](bool ok) {
        if (!ok) throw std::invalid_argument("network topology changed during retune");
    };
    match(m.nodes.size() == prev.nodes.size() && m.drivers.size() == prev.drivers.size() &&
          m.ducts.size() == prev.ducts.size() && m.outlets.size() == prev.outlets.size());
    validate_model(m);
    for (std::size_t i = 0; i < m.drivers.size(); ++i)
        match(m.drivers[i].front == prev.drivers[i].front && m.drivers[i].back == prev.drivers[i].back);
    for (std::size_t i = 0; i < m.ducts.size(); ++i)
        match(m.ducts[i].from == prev.ducts[i].from && m.ducts[i].to == prev.ducts[i].to);
    for (std::size_t i = 0; i < m.outlets.size(); ++i)
        match(m.outlets[i].node == prev.outlets[i].node);
    impl_->m = m;
}
void Network::solve(double hz, Sample& out, bool reference) {
    impl_->run(hz, out, reference, nullptr);
}
void Network::solve_loaded(double hz, Sample& out, const std::vector<Complex>& Z) {
    std::size_t n = impl_->loads.size();
    if (Z.size() != n*n || !std::all_of(Z.begin(), Z.end(), finite))
        throw std::invalid_argument("expected finite N by N outlet impedance matrix");
    impl_->run(hz, out, true, Z.data());
}
bool Network::used_reference() const noexcept { return impl_->reference; }

} // namespace acusim
