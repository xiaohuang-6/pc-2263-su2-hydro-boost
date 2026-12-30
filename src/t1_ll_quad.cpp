// Zero-dependency ISO C++17 cross-check for T1 1-loop LL quadrature and T3 1-loop MCT integrals.
#include <cmath>
#include <complex>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>

namespace {
constexpr double kPi = 3.1415926535897932384626433832795;

// 64-point Gauss-Legendre rule on [-1, 1] computed via Newton iteration on Legendre P_64.
void build_gl64(std::vector<double>& x, std::vector<double>& w) {
    constexpr int N = 64;
    x.assign(N, 0.0);
    w.assign(N, 0.0);
    for (int i = 0; i < N / 2; ++i) {
        double z = std::cos(kPi * (i + 0.75) / (N + 0.5));
        double pp = 0.0;
        for (int it = 0; it < 40; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= N; ++j) {
                double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = N * (z * p1 - p2) / (z * z - 1.0);
            double dz = p1 / pp;
            z -= dz;
            if (std::abs(dz) < 1e-16) break;
        }
        x[i] = -z;
        x[N - 1 - i] = z;
        double wi = 2.0 / ((1.0 - z * z) * pp * pp);
        w[i] = wi;
        w[N - 1 - i] = wi;
    }
}

std::complex<double> t1_integral_gl(const std::vector<double>& gx, const std::vector<double>& gw,
                                    double g0, double D, double chi, double Lam, double k, double om) {
    std::complex<double> Z(0.5 * D * k * k, -om);
    // Split [-Lam, Lam] into logarithmic/linear panels to resolve small |Z|.
    std::vector<double> knots = {0.0, 1e-3, 1e-2, 0.1, 0.5, 2.0, 10.0, Lam};
    std::vector<double> panels;
    for (double v : knots) {
        if (v <= Lam && (panels.empty() || v > panels.back() + 1e-15)) panels.push_back(v);
    }
    if (panels.back() < Lam - 1e-15) panels.push_back(Lam);
    std::complex<double> sum(0.0, 0.0);
    for (size_t p = 0; p + 1 < panels.size(); ++p) {
        double a = panels[p], b = panels[p + 1];
        double mid = 0.5 * (a + b), half = 0.5 * (b - a);
        for (size_t i = 0; i < gx.size(); ++i) {
            double u = mid + half * gx[i];
            std::complex<double> val = 4.0 * chi * g0 * g0 * u * u / (kPi * (Z + 2.0 * D * u * u));
            sum += half * gw[i] * val;
        }
    }
    return sum;  // Factor of 2 for evenness cancels 1/(2*pi) -> 1/pi
}

double mct_Is(const std::vector<double>& gx, const std::vector<double>& gw, double r) {
    auto integrate = [&](double a, double b, auto f) {
        double mid = 0.5 * (a + b), half = 0.5 * (b - a);
        double s = 0.0;
        for (size_t i = 0; i < gx.size(); ++i) s += half * gw[i] * f(mid + half * gx[i]);
        return s;
    };
    double s = 0.0;
    // u in (0, 1): substitute u = t^2 near 0 and 1-u = t^2 near 1 for smoothness
    s += integrate(0.0, std::sqrt(0.5), [&](double t) {
        double u = t * t;
        return (2.0 * t / (2.0 * kPi)) / (t * t * t + r * std::pow(1.0 - u, 1.5));
    });
    s += integrate(0.0, std::sqrt(0.5), [&](double t) {
        double v = t * t;
        return (2.0 * t / (2.0 * kPi)) / (std::pow(1.0 - v, 1.5) + r * t * t * t);
    });
    // u < 0 and u > 1 with v = t^2 and tail t = 1/y
    std::vector<double> knots = {0.0, 0.5, 1.5, 4.0, 12.0, 40.0};
    for (size_t p = 0; p + 1 < knots.size(); ++p) {
        s += integrate(knots[p], knots[p + 1], [&](double t) {
            return (2.0 * t / (2.0 * kPi)) / (t * t * t + r * std::pow(1.0 + t * t, 1.5));
        });
        s += integrate(knots[p], knots[p + 1], [&](double t) {
            return (2.0 * t / (2.0 * kPi)) / (std::pow(1.0 + t * t, 1.5) + r * t * t * t);
        });
    }
    double tcut = knots.back();
    s += integrate(0.0, 1.0 / tcut, [&](double y) {
        double t = 1.0 / y;
        double jac = t * t;
        return jac * (2.0 * t / (2.0 * kPi)) / (t * t * t + r * std::pow(1.0 + t * t, 1.5));
    });
    s += integrate(0.0, 1.0 / tcut, [&](double y) {
        double t = 1.0 / y;
        double jac = t * t;
        return jac * (2.0 * t / (2.0 * kPi)) / (std::pow(1.0 + t * t, 1.5) + r * t * t * t);
    });
    return s;
}

double solve_mct_r(const std::vector<double>& gx, const std::vector<double>& gw, double I0, int Ns, double alpha) {
    double lo = 0.05, hi = 100.0;
    auto f = [&](double r) { return r * mct_Is(gx, gw, r) - ((Ns * r + alpha * alpha) / (2.0 * r)) * I0; };
    for (int it = 0; it < 100; ++it) {
        double mid = 0.5 * (lo + hi);
        if (f(mid) > 0.0) hi = mid;
        else lo = mid;
    }
    return 0.5 * (lo + hi);
}
}  // namespace

int main(int argc, char** argv) {
    std::string out_path = (argc > 1) ? argv[1] : "data/cpp_quad_t1_t3.json";
    std::vector<double> gx, gw;
    build_gl64(gx, gw);

    struct Bench { double g0, D, chi, Lam, k, om; };
    std::vector<Bench> bs = {
        {1.0, 1.0, 0.25, 10.0, 0.0, 0.01},
        {1.0, 1.0, 0.25, 100.0, 0.0, 0.001},
        {0.5, 1.0, 0.25, 50.0, 0.1, 0.01},
        {1.0, 0.5, 0.25, 20.0, 0.05, 0.0},
    };

    double I0 = mct_Is(gx, gw, 1.0);
    std::ofstream out(out_path);
    out << std::setprecision(17);
    out << "{\n  \"t1_benchmarks\": [\n";
    for (size_t i = 0; i < bs.size(); ++i) {
        auto b = bs[i];
        auto v = t1_integral_gl(gx, gw, b.g0, b.D, b.chi, b.Lam, b.k, b.om);
        out << "    {\"re\": " << v.real() << ", \"im\": " << v.imag() << "}"
            << (i + 1 < bs.size() ? "," : "") << "\n";
    }
    out << "  ],\n";
    out << "  \"mct_I0\": " << I0 << ",\n";
    struct Case { const char* name; int Ns; double alpha; };
    std::vector<Case> cs = {
        {"U1_two_Burgers_decoupled", 1, 1.0},
        {"DNGV_2mode_lam_phi_0", 1, 0.0},
        {"SU2_4mode_alpha_1", 3, 1.0},
        {"SU2_4mode_alpha_0", 3, 0.0},
        {"SU3_9mode_alpha_1", 8, 1.0},
    };
    out << "  \"mct_cases\": [\n";
    for (size_t i = 0; i < cs.size(); ++i) {
        double r = solve_mct_r(gx, gw, I0, cs[i].Ns, cs[i].alpha);
        double As = std::sqrt(mct_Is(gx, gw, r));
        out << "    {\"label\": \"" << cs[i].name << "\", \"r\": " << r << ", \"As_over_Lam\": " << As << "}"
            << (i + 1 < cs.size() ? "," : "") << "\n";
    }
    out << "  ]\n}\n";
    std::cout << "Wrote " << out_path << " (I0=" << std::setprecision(15) << I0 << ")\n";
    return 0;
}
