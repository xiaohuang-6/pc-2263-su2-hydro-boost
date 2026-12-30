// Zero-dependency ISO C++17 sparse linear-response boundary-driven Lindblad NESS solver
// in the exact U(1)_z-preserving, R_x(pi)-odd Pauli basis (for N=2..7, and N=8 if memory allows).
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <queue>
#include <string>
#include <unordered_map>
#include <vector>

namespace {
// Encode an N-site Pauli string as uint64_t (2 bits per site: 0=I, 1=X, 2=Y, 3=Z).
// For -i[P_a, P_b]: returns (coeff in {-2, 0, +2}, result_pauli).
inline int mul_phase_1(int a, int b, int& out) {
    // returns exponent of i mod 4 (0:1, 1:i, 2:-1, 3:-i)
    static constexpr int p[4][4] = {
        {0, 0, 0, 0},
        {0, 0, 1, 3},
        {0, 3, 0, 1},
        {0, 1, 3, 0},
    };
    out = a ^ b;
    return p[a][b];
}

struct Term {
    double c;
    int i, j;
    int pi, pj;  // both equal for XX, YY, ZZ
};

struct SolverResult {
    int N;
    std::string model;
    double Gamma, J2, Delta;
    size_t dim;
    int iters;
    double rel_res;
    double j_nn, j_end, D_eff, bound_5068_log;
};

struct SparseMat {
    size_t n;
    std::vector<size_t> row_ptr;
    std::vector<uint32_t> col_idx;
    std::vector<double> val;

    void apply(const std::vector<double>& x, std::vector<double>& y) const {
        y.assign(n, 0.0);
        for (size_t i = 0; i < n; ++i) {
            double s = 0.0;
            for (size_t p = row_ptr[i]; p < row_ptr[i + 1]; ++p) s += val[p] * x[col_idx[p]];
            y[i] = s;
        }
    }
};

SolverResult solve_model(const std::string& model, int N, double Gamma, double J2, double Delta,
                         int max_iters = 12000, double tol = 1e-12) {
    std::vector<Term> hterms;
    for (int i = 0; i < N - 1; ++i) {
        hterms.push_back({0.25, i, i + 1, 1, 1});
        hterms.push_back({0.25, i, i + 1, 2, 2});
        hterms.push_back({0.25 * Delta, i, i + 1, 3, 3});
    }
    if (std::abs(J2) > 0.0) {
        for (int i = 0; i < N - 2; ++i) {
            hterms.push_back({0.25 * J2, i, i + 2, 1, 1});
            hterms.push_back({0.25 * J2, i, i + 2, 2, 2});
            hterms.push_back({0.25 * J2, i, i + 2, 3, 3});
        }
    }

    // Build exact reachable Krylov Pauli subspace from {Z_0, Z_{N-1}}.
    // Note: -i[H, B] is strictly real and skew-symmetric in the Pauli basis!
    // Store columns via BFS, then convert to CSR.
    auto set_p = [](uint64_t s, int idx, int p) -> uint64_t {
        return (s & ~(uint64_t(3) << (2 * idx))) | (uint64_t(p) << (2 * idx));
    };
    auto get_p = [](uint64_t s, int idx) -> int { return static_cast<int>((s >> (2 * idx)) & 3); };

    uint64_t z0 = set_p(0, 0, 3);
    uint64_t zN = set_p(0, N - 1, 3);
    std::unordered_map<uint64_t, uint32_t> id_map;
    std::vector<uint64_t> states;
    std::queue<uint32_t> q;
    auto push_state = [&](uint64_t s) -> uint32_t {
        auto it = id_map.find(s);
        if (it != id_map.end()) return it->second;
        uint32_t id = static_cast<uint32_t>(states.size());
        id_map.emplace(s, id);
        states.push_back(s);
        q.push(id);
        return id;
    };
    uint32_t id_z0 = push_state(z0);
    uint32_t id_zN = push_state(zN);

    // Adjacency stored as rows: since -i[H, B] is skew-symmetric, entry (row, col) = -entry (col, row)!
    std::vector<std::vector<std::pair<uint32_t, double>>> cols;
    while (!q.empty()) {
        uint32_t col = q.front();
        q.pop();
        uint64_t b = states[col];
        std::vector<std::pair<uint32_t, double>> cvec;
        double diss = ((get_p(b, 0) != 0) ? -Gamma : 0.0) + ((get_p(b, N - 1) != 0) ? -Gamma : 0.0);
        cvec.push_back({col, diss});
        for (const auto& t : hterms) {
            int bi = get_p(b, t.i), bj = get_p(b, t.j);
            int oi = 0, oj = 0;
            int e1 = mul_phase_1(t.pi, bi, oi);
            int e2 = mul_phase_1(t.pj, bj, oj);
            int anti = ((bi != 0 && bi != t.pi) ? 1 : 0) ^ ((bj != 0 && bj != t.pj) ? 1 : 0);
            if (!anti) continue;
            // [t, b] = 2 * i^{(e1+e2)%4} * m; multiply by -i => -2 * i^{(e1+e2+1)%4} = +2 * i^{(e1+e2+3)%4}
            int em = (e1 + e2 + 3) & 3;
            double sgn = (em == 0) ? 2.0 : ((em == 2) ? -2.0 : 0.0);
            uint64_t nb = set_p(set_p(b, t.i, oi), t.j, oj);
            uint32_t row = push_state(nb);
            double v = sgn * t.c;
            cvec.push_back({row, v});
        }
        // Merge duplicates
        std::sort(cvec.begin(), cvec.end());
        std::vector<std::pair<uint32_t, double>> merged;
        for (const auto& kv : cvec) {
            if (!merged.empty() && merged.back().first == kv.first) merged.back().second += kv.second;
            else merged.push_back(kv);
        }
        cols.push_back(std::move(merged));
    }

    size_t dim = states.size();
    // Build CSR (note row r gets (col, v) from cols[col], keeping diag != 0).
    std::vector<size_t> counts(dim, 0);
    for (const auto& cv : cols)
        for (const auto& kv : cv)
            if (std::abs(kv.second) > 0.0) ++counts[kv.first];
    SparseMat A;
    A.n = dim;
    A.row_ptr.assign(dim + 1, 0);
    for (size_t i = 0; i < dim; ++i) A.row_ptr[i + 1] = A.row_ptr[i] + counts[i];
    A.col_idx.assign(A.row_ptr[dim], 0);
    A.val.assign(A.row_ptr[dim], 0.0);
    std::vector<size_t> pos = A.row_ptr;
    for (size_t c = 0; c < dim; ++c) {
        for (const auto& kv : cols[c]) {
            if (std::abs(kv.second) > 0.0) {
                size_t p = pos[kv.first]++;
                A.col_idx[p] = static_cast<uint32_t>(c);
                A.val[p] = kv.second;
            }
        }
    }

    // Wait: sign convention! Equation is A x = -src, where src[z0] = +Gamma/2, src[zN] = -Gamma/2.
    std::vector<double> rhs(dim, 0.0);
    rhs[id_z0] = -0.5 * Gamma;
    rhs[id_zN] = +0.5 * Gamma;

    // Solve A x = rhs using left-Jacobi-preconditioned restarted GMRES(40).
    // Monotonically convergent on skew-symmetric-dominant Liouvillians!
    std::vector<double> minv(dim, 1.0);
    for (size_t i = 0; i < dim; ++i) {
        double d = 0.0;
        for (size_t p = A.row_ptr[i]; p < A.row_ptr[i + 1]; ++p)
            if (A.col_idx[p] == i) { d = A.val[p]; break; }
        minv[i] = (std::abs(d) > 1e-12) ? (1.0 / d) : (-1.0 / Gamma);
    }
    auto dot = [](const std::vector<double>& a, const std::vector<double>& b) {
        double s = 0.0;
        for (size_t i = 0; i < a.size(); ++i) s += a[i] * b[i];
        return s;
    };
    auto norm2 = [&](const std::vector<double>& a) { return std::sqrt(dot(a, a)); };
    auto apply_prec = [&](const std::vector<double>& src, std::vector<double>& dst) {
        dst.resize(dim);
        for (size_t i = 0; i < dim; ++i) dst[i] = minv[i] * src[i];
    };
    double rhs_norm = norm2(rhs);
    std::vector<double> x(dim, 0.0), r_raw(dim), r(dim), tmp(dim), w(dim);
    constexpr int m_restart = 40;
    int max_cycles = std::max(1, max_iters / m_restart);
    int it = 0;
    double rel = 1.0;
    std::vector<std::vector<double>> V(m_restart + 1, std::vector<double>(dim, 0.0));
    std::vector<double> H((m_restart + 1) * m_restart, 0.0);
    std::vector<double> cs_g(m_restart, 0.0), sn_g(m_restart, 0.0), g(m_restart + 1, 0.0);
    for (int cyc = 0; cyc < max_cycles; ++cyc) {
        A.apply(x, tmp);
        for (size_t i = 0; i < dim; ++i) r_raw[i] = rhs[i] - tmp[i];
        rel = norm2(r_raw) / rhs_norm;
        if (rel < tol) break;
        apply_prec(r_raw, r);
        double beta = norm2(r);
        if (beta < 1e-30) break;
        for (size_t i = 0; i < dim; ++i) V[0][i] = r[i] / beta;
        std::fill(g.begin(), g.end(), 0.0);
        std::fill(H.begin(), H.end(), 0.0);
        g[0] = beta;
        int k_done = 0;
        for (int k = 0; k < m_restart; ++k) {
            ++it;
            k_done = k + 1;
            A.apply(V[k], tmp);
            apply_prec(tmp, w);
            for (int j = 0; j <= k; ++j) {
                double hjk = dot(w, V[j]);
                H[j * m_restart + k] = hjk;
                for (size_t i = 0; i < dim; ++i) w[i] -= hjk * V[j][i];
            }
            // Re-orthogonalize once (classical Gram-Schmidt x2) for machine-precision stability
            for (int j = 0; j <= k; ++j) {
                double hjk = dot(w, V[j]);
                H[j * m_restart + k] += hjk;
                for (size_t i = 0; i < dim; ++i) w[i] -= hjk * V[j][i];
            }
            double h_next = norm2(w);
            H[(k + 1) * m_restart + k] = h_next;
            if (h_next > 1e-15) {
                for (size_t i = 0; i < dim; ++i) V[k + 1][i] = w[i] / h_next;
            }
            for (int j = 0; j < k; ++j) {
                double h1 = H[j * m_restart + k], h2 = H[(j + 1) * m_restart + k];
                H[j * m_restart + k] = cs_g[j] * h1 + sn_g[j] * h2;
                H[(j + 1) * m_restart + k] = -sn_g[j] * h1 + cs_g[j] * h2;
            }
            double hkk = H[k * m_restart + k], hk1 = H[(k + 1) * m_restart + k];
            double denom = std::hypot(hkk, hk1);
            cs_g[k] = (denom > 0.0) ? (hkk / denom) : 1.0;
            sn_g[k] = (denom > 0.0) ? (hk1 / denom) : 0.0;
            H[k * m_restart + k] = cs_g[k] * hkk + sn_g[k] * hk1;
            H[(k + 1) * m_restart + k] = 0.0;
            double gk = g[k];
            g[k] = cs_g[k] * gk;
            g[k + 1] = -sn_g[k] * gk;
            if (std::abs(g[k + 1]) / beta < tol * 0.1 || h_next <= 1e-15) break;
        }
        std::vector<double> y(k_done, 0.0);
        for (int i = k_done - 1; i >= 0; --i) {
            double s = g[i];
            for (int j = i + 1; j < k_done; ++j) s -= H[i * m_restart + j] * y[j];
            y[i] = (std::abs(H[i * m_restart + i]) > 1e-30) ? (s / H[i * m_restart + i]) : 0.0;
        }
        for (int j = 0; j < k_done; ++j)
            for (size_t i = 0; i < dim; ++i) x[i] += y[j] * V[j][i];
    }

    // Recompute exact residual ||A x - rhs|| / ||rhs||
    std::vector<double> ax;
    A.apply(x, ax);
    double r2 = 0.0;
    for (size_t i = 0; i < dim; ++i) { double d = ax[i] - rhs[i]; r2 += d * d; }
    rel = std::sqrt(r2) / rhs_norm;

    // Extract bond-01 nearest-neighbor current and exact endpoint current j_end = Gamma*(0.5 - x[z0])/2!
    uint64_t xy01 = set_p(set_p(0, 0, 1), 1, 2);
    uint64_t yx01 = set_p(set_p(0, 0, 2), 1, 1);
    double j_nn = 0.0;
    if (id_map.count(xy01) && id_map.count(yx01))
        j_nn = 0.25 * (x[id_map[xy01]] - x[id_map[yx01]]);
    double j_end = 0.5 * Gamma * (0.5 - x[id_z0]);
    double D_eff = 2.0 * (N - 1) * j_end;
    double bound = ((1.0 / Gamma + 2.0 * Gamma) / 9.0) * std::log(static_cast<double>(N));
    return {N, model, Gamma, J2, Delta, dim, it, rel, j_nn, j_end, D_eff, bound};
}
}  // namespace

int main(int argc, char** argv) {
    std::string out_path = (argc > 1) ? argv[1] : "data/lindblad_t4.json";
    int n_max = (argc > 2) ? std::stoi(argv[2]) : 7;
    double Gamma = 1.0;

    std::vector<SolverResult> res;
    struct Spec { const char* name; double J2, Delta; int nmax_cap; };
    std::vector<Spec> specs = {
        {"XXX", 0.0, 1.0, n_max},
        {"J1J2_0p25", 0.25, 1.0, std::min(n_max, 6)},
        {"J1J2_0p50", 0.50, 1.0, std::min(n_max, 6)},
        {"XXZ_0p50", 0.0, 0.50, std::min(n_max, 6)},
        {"XXZ_1p50", 0.0, 1.50, std::min(n_max, 6)},
    };
    for (const auto& sp : specs) {
        for (int N = 2; N <= sp.nmax_cap; ++N) {
            auto r = solve_model(sp.name, N, Gamma, sp.J2, sp.Delta);
            std::cout << sp.name << " N=" << N << " dim=" << r.dim << " it=" << r.iters
                      << " res=" << r.rel_res << " D_eff=" << std::setprecision(10) << r.D_eff
                      << " j_end=" << r.j_end << " j_nn=" << r.j_nn
                      << " bound5068=" << r.bound_5068_log << "\n";
            res.push_back(r);
        }
    }
    std::ofstream out(out_path);
    out << std::setprecision(15);
    out << "{\n  \"Gamma\": " << Gamma << ",\n  \"runs\": [\n";
    for (size_t i = 0; i < res.size(); ++i) {
        const auto& r = res[i];
        out << "    {\"model\": \"" << r.model << "\", \"N\": " << r.N
            << ", \"J2\": " << r.J2 << ", \"Delta\": " << r.Delta
            << ", \"dim\": " << r.dim << ", \"iters\": " << r.iters
            << ", \"rel_res\": " << r.rel_res
            << ", \"j_nn\": " << r.j_nn << ", \"j_end\": " << r.j_end
            << ", \"D_eff\": " << r.D_eff << ", \"bound_5068_asym\": " << r.bound_5068_log << "}"
            << (i + 1 < res.size() ? "," : "") << "\n";
    }
    out << "  ]\n}\n";
    return 0;
}
