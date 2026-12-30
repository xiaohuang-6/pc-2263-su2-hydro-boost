// Zero-dependency ISO C++17 SO(3)-symmetric classical spin chain brickwall circuit benchmark:
//   eta = 0: EXACT Yang-Baxter integrable classical Landau-Lifshitz map (KIP 2020/2021)
//   eta = 0.5: Smoothly deformed SO(3)-symmetric non-integrable intermediate map
//   eta = 1: Non-integrable discrete Heisenberg bond rotation (identical SO(3)xPxT & Haar measure!)
// Measures zero-noise return probability C(0,t) ~ t^{-1/z} AND windowed M_2(t).
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>
#include <vector>

namespace {
struct Vec3 { double x, y, z; };
inline Vec3 add(Vec3 a, Vec3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline Vec3 sub(Vec3 a, Vec3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline Vec3 scale(Vec3 a, double s) { return {a.x * s, a.y * s, a.z * s}; }
inline double dot(Vec3 a, Vec3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline Vec3 cross(Vec3 a, Vec3 b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

inline void apply_pair(Vec3& s1, Vec3& s2, double tau, double eta) {
    Vec3 M = add(s1, s2);
    double m2 = dot(M, M);
    if (m2 < 1e-24) return;
    double m = std::sqrt(m2);
    double theta = (1.0 - eta) * (2.0 * std::atan(tau / m)) + eta * (tau * m);
    double c = std::cos(theta), s = std::sin(theta);
    Vec3 ux_s1 = scale(cross(M, s1), 1.0 / m);
    Vec3 s1p = add(add(scale(s1, c), scale(ux_s1, s)), scale(M, 0.5 * (1.0 - c)));
    s2 = sub(M, s1p);
    s1 = s1p;
}

inline Vec3 rand_unit(std::mt19937_64& rng, std::normal_distribution<double>& nd) {
    Vec3 v{nd(rng), nd(rng), nd(rng)};
    return scale(v, 1.0 / std::sqrt(dot(v, v)));
}

struct ChainResult {
    std::string name;
    double tau, eta;
    int L, samples;
    std::vector<double> times, C0, D_eff_C0, m2_win, beta_local;
    double beta_late, beta_se, max_Q_err, max_norm_err;
};

ChainResult run_chain(const std::string& name, double tau, double eta, int L, int samples,
                      const std::vector<int>& meas_steps, uint64_t seed) {
    ChainResult cr{name, tau, eta, L, samples, {}, {}, {}, {}, {}, 0.0, 0.0, 0.0, 0.0};
    int nt = static_cast<int>(meas_steps.size());
    int dmax = 48;
    std::vector<std::vector<double>> C(nt, std::vector<double>(dmax + 1, 0.0));
    std::mt19937_64 rng(seed);
    std::normal_distribution<double> nd(0.0, 1.0);
    std::vector<Vec3> s(L), s0(L);

    for (int smp = 0; smp < samples; ++smp) {
        Vec3 Q0{0.0, 0.0, 0.0};
        for (int j = 0; j < L; ++j) {
            s[j] = rand_unit(rng, nd);
            s0[j] = s[j];
            Q0 = add(Q0, s[j]);
        }
        int step = 0;
        for (int ti = 0; ti < nt; ++ti) {
            int target = meas_steps[ti];
            while (step < target) {
                for (int j = 0; j < L; j += 2) apply_pair(s[j], s[(j + 1) % L], tau, eta);
                for (int j = 1; j < L; j += 2) apply_pair(s[j], s[(j + 1) % L], tau, eta);
                ++step;
            }
            Vec3 Q{0.0, 0.0, 0.0};
            for (int j = 0; j < L; ++j) {
                Q = add(Q, s[j]);
                double ne = std::abs(std::sqrt(dot(s[j], s[j])) - 1.0);
                if (ne > cr.max_norm_err) cr.max_norm_err = ne;
            }
            Vec3 dQ = sub(Q, Q0);
            double qe = std::sqrt(dot(dQ, dQ));
            if (qe > cr.max_Q_err) cr.max_Q_err = qe;
            for (int d = 0; d <= dmax; ++d) {
                double acc = 0.0;
                for (int j = 0; j < L; ++j) {
                    if (d == 0) acc += dot(s0[j], s[j]);
                    else acc += 0.5 * (dot(s0[j], s[(j + d) % L]) + dot(s0[j], s[(j + L - d) % L]));
                }
                C[ti][d] += acc / L;
            }
        }
    }

    constexpr double kPi = 3.1415926535897932384626433832795;
    for (int ti = 0; ti < nt; ++ti) {
        double tval = static_cast<double>(meas_steps[ti]);
        cr.times.push_back(tval);
        double c0 = C[ti][0] / samples;
        cr.C0.push_back(c0);
        cr.D_eff_C0.push_back(1.0 / (4.0 * kPi * tval * c0 * c0));
        double norm = c0, m2 = 0.0;
        for (int d = 1; d <= dmax; ++d) {
            double v = C[ti][d] / samples;
            if (v < 0.0) break;
            norm += 2.0 * v;
            m2 += 2.0 * d * d * v;
        }
        cr.m2_win.push_back(m2 / norm);
    }
    cr.beta_local.push_back(0.0);
    for (int ti = 1; ti < nt; ++ti) {
        double b = -(std::log(cr.C0[ti]) - std::log(cr.C0[ti - 1]))
                   / (std::log(cr.times[ti]) - std::log(cr.times[ti - 1]));
        cr.beta_local.push_back(b);
    }
    int i0 = std::max(0, nt - 5), cnt = nt - i0;
    double sx = 0, sy = 0, sxx = 0, sxy = 0;
    for (int ti = i0; ti < nt; ++ti) {
        double lx = std::log(cr.times[ti]), ly = -std::log(cr.C0[ti]);
        sx += lx; sy += ly; sxx += lx * lx; sxy += lx * ly;
    }
    double mx = sx / cnt, my = sy / cnt;
    cr.beta_late = (sxy - cnt * mx * my) / (sxx - cnt * mx * mx);
    double sse = 0.0;
    for (int ti = i0; ti < nt; ++ti) {
        double lx = std::log(cr.times[ti]), ly = -std::log(cr.C0[ti]);
        double r = ly - (my + cr.beta_late * (lx - mx));
        sse += r * r;
    }
    cr.beta_se = std::sqrt((sse / std::max(1, cnt - 2)) / (sxx - cnt * mx * mx));
    return cr;
}
}  // namespace

int main(int argc, char** argv) {
    std::string out_path = (argc > 1) ? argv[1] : "data/classical_t5.json";
    int L = (argc > 2) ? std::stoi(argv[2]) : 192;
    int samples = (argc > 3) ? std::stoi(argv[3]) : 3600;
    double tau = 0.6;
    std::vector<int> meas = {8, 14, 22, 32, 46, 66, 92, 128};

    std::vector<ChainResult> out_r;
    out_r.push_back(run_chain("integrable_YB_eta0", tau, 0.0, L, samples, meas, 226311ULL));
    out_r.push_back(run_chain("deformed_eta0p5", tau, 0.5, L, samples, meas, 226312ULL));
    out_r.push_back(run_chain("nonintegrable_Heis_eta1", tau, 1.0, L, samples, meas, 226313ULL));

    std::ofstream out(out_path);
    out << std::setprecision(12);
    out << "{\n  \"L\": " << L << ",\n  \"samples\": " << samples << ",\n  \"tau\": " << tau << ",\n  \"chains\": [\n";
    for (size_t i = 0; i < out_r.size(); ++i) {
        const auto& c = out_r[i];
        out << "    {\n      \"name\": \"" << c.name << "\", \"eta\": " << c.eta
            << ", \"beta_late\": " << c.beta_late << ", \"beta_se\": " << c.beta_se
            << ", \"max_Q_err\": " << c.max_Q_err << ", \"max_norm_err\": " << c.max_norm_err << ",\n";
        auto dump = [&](const char* key, const std::vector<double>& v, bool comma) {
            out << "      \"" << key << "\": [";
            for (size_t k = 0; k < v.size(); ++k) out << v[k] << (k + 1 < v.size() ? ", " : "");
            out << "]" << (comma ? "," : "") << "\n";
        };
        dump("times", c.times, true);
        dump("C0", c.C0, true);
        dump("D_eff_C0", c.D_eff_C0, true);
        dump("m2_win", c.m2_win, true);
        dump("beta_local", c.beta_local, false);
        out << "    }" << (i + 1 < out_r.size() ? "," : "") << "\n";
        std::cout << c.name << ": beta(C0)=" << c.beta_late << " +/- " << c.beta_se
                  << "  C0(last)=" << c.C0.back() << "  D_eff_C0(last)=" << c.D_eff_C0.back()
                  << "  m2_win(last)=" << c.m2_win.back()
                  << "  max_Q_err=" << c.max_Q_err << "  max_norm_err=" << c.max_norm_err << "\n";
    }
    out << "  ]\n}\n";
    return 0;
}
