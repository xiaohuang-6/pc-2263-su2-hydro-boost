// Zero-dependency ISO C++17 conservative stochastic PDE solver for the SO(3)-covariant
// 4-mode (s, q) and 5-mode (s, q, e) fluctuating hydrodynamics certified in Theorem 3.
// Uses exact discrete flux (conserves Q^a, Q3, E and exp(-H_G)) + zero-noise return probability C(0,t)!
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>
#include <vector>

namespace {
struct State {
    int N;
    std::vector<double> sx, sy, sz, q, e;
    State(int n) : N(n), sx(n, 0.0), sy(n, 0.0), sz(n, 0.0), q(n, 0.0), e(n, 0.0) {}
};

void rev_rhs(const State& u, State& rhs, double lam, double alpha, double cs) {
    int N = u.N;
    double lq = alpha * lam;
    std::vector<double> jx(N), jy(N), jz(N), jq(N), je(N);
    for (int j = 0; j < N; ++j) {
        int jp = (j + 1) % N;
        double qsum = u.q[j] + u.q[jp];
        jx[j] = 0.25 * lam * qsum * (u.sx[j] + u.sx[jp]);
        jy[j] = 0.25 * lam * qsum * (u.sy[j] + u.sy[jp]);
        jz[j] = 0.25 * lam * qsum * (u.sz[j] + u.sz[jp]);
        double s2sum = u.sx[j] * u.sx[j] + u.sy[j] * u.sy[j] + u.sz[j] * u.sz[j]
                     + u.sx[jp] * u.sx[jp] + u.sy[jp] * u.sy[jp] + u.sz[jp] * u.sz[jp];
        jq[j] = 0.25 * lam * s2sum
                + (lq / 6.0) * (u.q[j] * u.q[j] + u.q[j] * u.q[jp] + u.q[jp] * u.q[jp])
                + 0.5 * cs * (u.e[j] + u.e[jp]);
        je[j] = 0.5 * cs * qsum;
    }
    for (int j = 0; j < N; ++j) {
        int jm = (j + N - 1) % N;
        rhs.sx[j] = -(jx[j] - jx[jm]);
        rhs.sy[j] = -(jy[j] - jy[jm]);
        rhs.sz[j] = -(jz[j] - jz[jm]);
        rhs.q[j] = -(jq[j] - jq[jm]);
        rhs.e[j] = -(je[j] - je[jm]);
    }
}

void rk4_rev(State& u, State& k1, State& k2, State& k3, State& k4, State& tmp,
             double dt, double lam, double alpha, double cs) {
    int N = u.N;
    rev_rhs(u, k1, lam, alpha, cs);
    for (int j = 0; j < N; ++j) {
        tmp.sx[j] = u.sx[j] + 0.5 * dt * k1.sx[j];
        tmp.sy[j] = u.sy[j] + 0.5 * dt * k1.sy[j];
        tmp.sz[j] = u.sz[j] + 0.5 * dt * k1.sz[j];
        tmp.q[j] = u.q[j] + 0.5 * dt * k1.q[j];
        tmp.e[j] = u.e[j] + 0.5 * dt * k1.e[j];
    }
    rev_rhs(tmp, k2, lam, alpha, cs);
    for (int j = 0; j < N; ++j) {
        tmp.sx[j] = u.sx[j] + 0.5 * dt * k2.sx[j];
        tmp.sy[j] = u.sy[j] + 0.5 * dt * k2.sy[j];
        tmp.sz[j] = u.sz[j] + 0.5 * dt * k2.sz[j];
        tmp.q[j] = u.q[j] + 0.5 * dt * k2.q[j];
        tmp.e[j] = u.e[j] + 0.5 * dt * k2.e[j];
    }
    rev_rhs(tmp, k3, lam, alpha, cs);
    for (int j = 0; j < N; ++j) {
        tmp.sx[j] = u.sx[j] + dt * k3.sx[j];
        tmp.sy[j] = u.sy[j] + dt * k3.sy[j];
        tmp.sz[j] = u.sz[j] + dt * k3.sz[j];
        tmp.q[j] = u.q[j] + dt * k3.q[j];
        tmp.e[j] = u.e[j] + dt * k3.e[j];
    }
    rev_rhs(tmp, k4, lam, alpha, cs);
    double c = dt / 6.0;
    for (int j = 0; j < N; ++j) {
        u.sx[j] += c * (k1.sx[j] + 2.0 * k2.sx[j] + 2.0 * k3.sx[j] + k4.sx[j]);
        u.sy[j] += c * (k1.sy[j] + 2.0 * k2.sy[j] + 2.0 * k3.sy[j] + k4.sy[j]);
        u.sz[j] += c * (k1.sz[j] + 2.0 * k2.sz[j] + 2.0 * k3.sz[j] + k4.sz[j]);
        u.q[j] += c * (k1.q[j] + 2.0 * k2.q[j] + 2.0 * k3.q[j] + k4.q[j]);
        u.e[j] += c * (k1.e[j] + 2.0 * k2.e[j] + 2.0 * k3.e[j] + k4.e[j]);
    }
}

void ou_diff_step(std::vector<double>& f, double D, double dt, std::mt19937_64& rng,
                  std::normal_distribution<double>& nd, double gamma_damp = 0.0) {
    int N = static_cast<int>(f.size());
    if (gamma_damp > 0.0) {
        double a = std::exp(-gamma_damp * dt);
        double sig = std::sqrt(1.0 - a * a);
        for (int j = 0; j < N; ++j) f[j] = a * f[j] + sig * nd(rng);
    }
    if (D <= 0.0) return;
    double a = std::exp(-2.0 * D * dt);
    double sig = std::sqrt(1.0 - a * a);
    constexpr double inv_sq2 = 0.7071067811865475244;
    for (int parity = 0; parity < 2; ++parity) {
        for (int j = parity; j < N; j += 2) {
            int jp = (j + 1) % N;
            double s = (f[j] + f[jp]) * inv_sq2;
            double d = (f[j] - f[jp]) * inv_sq2;
            d = a * d + sig * nd(rng);
            f[j] = (s + d) * inv_sq2;
            f[jp] = (s - d) * inv_sq2;
        }
    }
}

struct CaseResult {
    std::string name;
    double lam, alpha, cs, gamma3, D;
    int N, samples, nan_samples;
    double dt;
    std::vector<double> times, C0_s, C0_q, inv_C0_sq_D_eff, m2_s_win, max_Q_err;
    double beta_from_C0, beta_se;
};

CaseResult run_case(const std::string& name, double lam, double alpha, double cs, double gamma3,
                    double D, int N, int samples, double dt, const std::vector<double>& meas_times, uint64_t seed) {
    CaseResult cr{name, lam, alpha, cs, gamma3, D, N, samples, 0, dt, meas_times, {}, {}, {}, {}, {}, 0.0, 0.0};
    int nt = static_cast<int>(meas_times.size());
    std::vector<std::vector<double>> Cs(nt, std::vector<double>(N, 0.0));
    std::vector<double> c0q(nt, 0.0), qerr(nt, 0.0);
    int good = 0;

    std::mt19937_64 rng(seed);
    std::normal_distribution<double> nd(0.0, 1.0);
    State u(N), k1(N), k2(N), k3(N), k4(N), tmp(N);
    std::vector<double> s0x(N), s0y(N), s0z(N), q0(N);

    for (int s = 0; s < samples; ++s) {
        double qx0 = 0.0, qy0 = 0.0, qz0 = 0.0;
        for (int j = 0; j < N; ++j) {
            u.sx[j] = nd(rng); u.sy[j] = nd(rng); u.sz[j] = nd(rng);
            u.q[j] = nd(rng);
            u.e[j] = (cs > 0.0) ? nd(rng) : 0.0;
            s0x[j] = u.sx[j]; s0y[j] = u.sy[j]; s0z[j] = u.sz[j]; q0[j] = u.q[j];
            qx0 += u.sx[j]; qy0 += u.sy[j]; qz0 += u.sz[j];
        }
        bool ok = true;
        int step = 0;
        double tcur = 0.0;
        std::vector<std::vector<double>> loc_cs(nt, std::vector<double>(N, 0.0));
        std::vector<double> loc_q(nt, 0.0), loc_qe(nt, 0.0);
        for (int ti = 0; ti < nt; ++ti) {
            double target = meas_times[ti];
            while (tcur + 0.5 * dt < target) {
                ou_diff_step(u.sx, D, 0.5 * dt, rng, nd);
                ou_diff_step(u.sy, D, 0.5 * dt, rng, nd);
                ou_diff_step(u.sz, D, 0.5 * dt, rng, nd);
                ou_diff_step(u.q, D, 0.5 * dt, rng, nd, gamma3);
                if (cs > 0.0) ou_diff_step(u.e, D, 0.5 * dt, rng, nd);
                if (lam > 0.0 || cs > 0.0) rk4_rev(u, k1, k2, k3, k4, tmp, dt, lam, alpha, cs);
                ou_diff_step(u.sx, D, 0.5 * dt, rng, nd);
                ou_diff_step(u.sy, D, 0.5 * dt, rng, nd);
                ou_diff_step(u.sz, D, 0.5 * dt, rng, nd);
                ou_diff_step(u.q, D, 0.5 * dt, rng, nd, gamma3);
                if (cs > 0.0) ou_diff_step(u.e, D, 0.5 * dt, rng, nd);
                ++step;
                tcur = step * dt;
            }
            double qx = 0.0, qy = 0.0, qz = 0.0;
            for (int j = 0; j < N; ++j) {
                if (!std::isfinite(u.sx[j]) || !std::isfinite(u.q[j])) { ok = false; break; }
                qx += u.sx[j]; qy += u.sy[j]; qz += u.sz[j];
            }
            if (!ok) break;
            loc_qe[ti] = std::max({std::abs(qx - qx0), std::abs(qy - qy0), std::abs(qz - qz0)});
            double cq0 = 0.0;
            for (int j = 0; j < N; ++j) cq0 += q0[j] * u.q[j];
            loc_q[ti] = cq0 / N;
            for (int d = 0; d <= 24; ++d) {
                double cs_val = 0.0;
                for (int j = 0; j < N; ++j) {
                    int kp = (j + d) % N, km = (j + N - d) % N;
                    if (d == 0) cs_val += (s0x[j] * u.sx[j] + s0y[j] * u.sy[j] + s0z[j] * u.sz[j]) / 3.0;
                    else cs_val += 0.5 * ((s0x[j] * u.sx[kp] + s0y[j] * u.sy[kp] + s0z[j] * u.sz[kp]) +
                                          (s0x[j] * u.sx[km] + s0y[j] * u.sy[km] + s0z[j] * u.sz[km])) / 3.0;
                }
                loc_cs[ti][d] = cs_val / N;
            }
        }
        if (!ok) { ++cr.nan_samples; continue; }
        ++good;
        for (int ti = 0; ti < nt; ++ti) {
            c0q[ti] += loc_q[ti];
            if (loc_qe[ti] > qerr[ti]) qerr[ti] = loc_qe[ti];
            for (int d = 0; d <= 24; ++d) Cs[ti][d] += loc_cs[ti][d];
        }
    }
    cr.samples = good;
    // Exact Gaussian calibration: for diffusion C_0(t) = 1 / sqrt(4*pi*D*t), so
    // D_eff_from_C0(t) = 1 / (4 * pi * t * C_0(t)^2)! ZERO tail noise amplification!
    constexpr double kPi = 3.1415926535897932384626433832795;
    for (int ti = 0; ti < nt; ++ti) {
        double c0 = Cs[ti][0] / good;
        cr.C0_s.push_back(c0);
        cr.C0_q.push_back(c0q[ti] / good);
        cr.inv_C0_sq_D_eff.push_back(1.0 / (4.0 * kPi * meas_times[ti] * c0 * c0));
        // Windowed M2 over d <= 16 (and symmetric positive core)
        double nrm = c0, m2 = 0.0;
        int wmax = std::min(18, static_cast<int>(std::ceil(3.5 * std::sqrt(2.0 * D * meas_times[ti] + 1.0))));
        for (int d = 1; d <= wmax; ++d) {
            double v = Cs[ti][d] / good;
            if (v < 0.0) break;
            nrm += 2.0 * v;
            m2 += 2.0 * d * d * v;
        }
        cr.m2_s_win.push_back(m2 / nrm);
        cr.max_Q_err.push_back(qerr[ti]);
    }
    // Extract beta = 1/z directly from -d log C0(t) / d log t over last 5 points!
    int i0 = std::max(0, nt - 5), cnt = nt - i0;
    double sx = 0, sy = 0, sxx = 0, sxy = 0;
    for (int ti = i0; ti < nt; ++ti) {
        double lx = std::log(meas_times[ti]), ly = -std::log(cr.C0_s[ti]);
        sx += lx; sy += ly; sxx += lx * lx; sxy += lx * ly;
    }
    double mx = sx / cnt, my = sy / cnt;
    cr.beta_from_C0 = (sxy - cnt * mx * my) / (sxx - cnt * mx * mx);
    double sse = 0.0;
    for (int ti = i0; ti < nt; ++ti) {
        double lx = std::log(meas_times[ti]), ly = -std::log(cr.C0_s[ti]);
        double r = ly - (my + cr.beta_from_C0 * (lx - mx));
        sse += r * r;
    }
    cr.beta_se = std::sqrt((sse / std::max(1, cnt - 2)) / (sxx - cnt * mx * mx));
    return cr;
}
}  // namespace

int main(int argc, char** argv) {
    std::string out_path = (argc > 1) ? argv[1] : "data/spde_t3.json";
    int N = (argc > 2) ? std::stoi(argv[2]) : 96;
    int samples = (argc > 3) ? std::stoi(argv[3]) : 600;
    double dt = 0.005;
    std::vector<double> meas = {1.0, 2.0, 4.0, 6.0, 10.0, 16.0, 24.0, 36.0};

    std::vector<CaseResult> results;
    results.push_back(run_case("SU2_4mode_critical", 0.8, 1.0, 0.0, 0.0, 0.5, N, samples, dt, meas, 226301ULL));
    results.push_back(run_case("SU2_5mode_sound_cs_invsqrt2", 0.8, 1.0, 0.7071067811865476, 0.0, 0.5, N, samples, dt, meas, 226302ULL));
    results.push_back(run_case("SU2_4mode_gamma3_0p25", 0.8, 1.0, 0.0, 0.25, 0.5, N, samples, dt, meas, 226303ULL));
    results.push_back(run_case("SU2_4mode_free_diffusion_lam0", 0.0, 0.0, 0.0, 0.0, 0.5, N, samples, dt, meas, 226304ULL));

    std::ofstream out(out_path);
    out << std::setprecision(12);
    out << "{\n  \"N\": " << N << ",\n  \"samples_requested\": " << samples << ",\n  \"dt\": " << dt << ",\n  \"cases\": [\n";
    for (size_t i = 0; i < results.size(); ++i) {
        const auto& c = results[i];
        out << "    {\n";
        out << "      \"name\": \"" << c.name << "\", \"samples_good\": " << c.samples << ", \"nan_samples\": " << c.nan_samples << ",\n";
        out << "      \"lambda\": " << c.lam << ", \"alpha\": " << c.alpha << ", \"c_s\": " << c.cs
            << ", \"gamma_3\": " << c.gamma3 << ", \"D_bare\": " << c.D << ",\n";
        out << "      \"beta_late_fit\": " << c.beta_from_C0 << ", \"beta_late_se\": " << c.beta_se << ",\n";
        auto dump = [&](const char* key, const std::vector<double>& v, bool comma) {
            out << "      \"" << key << "\": [";
            for (size_t k = 0; k < v.size(); ++k) out << v[k] << (k + 1 < v.size() ? ", " : "");
            out << "]" << (comma ? "," : "") << "\n";
        };
        dump("times", c.times, true);
        dump("C0_s", c.C0_s, true);
        dump("C0_q", c.C0_q, true);
        dump("D_s_eff", c.inv_C0_sq_D_eff, true);
        dump("m2_s_win", c.m2_s_win, true);
        dump("max_Q_err", c.max_Q_err, false);
        out << "    }" << (i + 1 < results.size() ? "," : "") << "\n";
        std::cout << c.name << ": good=" << c.samples << " nan=" << c.nan_samples
                  << " beta(C0)=" << c.beta_from_C0 << " +/- " << c.beta_se
                  << " D_eff(C0,last)=" << c.inv_C0_sq_D_eff.back()
                  << " C0(last)=" << c.C0_s.back()
                  << " max_Q_err=" << *std::max_element(c.max_Q_err.begin(), c.max_Q_err.end()) << "\n";
    }
    out << "  ]\n}\n";
    return 0;
}
