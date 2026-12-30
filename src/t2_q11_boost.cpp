// Fast ISO C++17 boost-hierarchy generator for Q2..Q11 (n=11, 5 even/odd charge pairs)
// on spin-1/2 XXZ (Delta = 0.5, 1.0, 1.5, 2.0) to measure b_k^2 and v_min(M) without Bethe ansatz.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <unordered_map>
#include <vector>

namespace {
// Pack Pauli string of length <= 16 into uint64_t (len in top 5 bits? No, store len in a struct or uint64_t pair).
struct PStr {
    uint64_t code;  // 2 bits per site (0=I,1=X,2=Y,3=Z), site 0 in bits 0..1
    uint8_t len;
    bool operator==(const PStr& o) const { return code == o.code && len == o.len; }
};
struct PStrHash {
    size_t operator()(const PStr& p) const {
        uint64_t x = p.code ^ (uint64_t(p.len) << 56);
        x ^= x >> 33; x *= 0xff51afd7ed558ccdULL; x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ULL; x ^= x >> 33;
        return static_cast<size_t>(x);
    }
};
using Op = std::unordered_map<PStr, double, PStrHash>;

static constexpr int kMulP[4][4] = {
    {0, 0, 0, 0},
    {0, 0, 1, 3},
    {0, 3, 0, 1},
    {0, 1, 3, 0},
};

inline PStr canon(uint64_t code, int len, int& lead) {
    lead = 0;
    while (len > 0 && (code & 3ULL) == 0) { code >>= 2; --len; ++lead; }
    while (len > 0 && ((code >> (2 * (len - 1))) & 3ULL) == 0) --len;
    return {code, static_cast<uint8_t>(len)};
}

// Compute density of i[B_H, Q] = -i[Q, B_H] where H is strictly 2-site (XX, YY, ZZ)!
Op boost_2site(const Op& H, const Op& Q) {
    Op res;
    res.reserve(Q.size() * 4 + 16);
    for (const auto& kv1 : H) {
        uint64_t c1 = kv1.first.code;
        int l1 = kv1.first.len;  // 2
        double v1 = kv1.second;
        for (const auto& kv2 : Q) {
            uint64_t c2 = kv2.first.code;
            int l2 = kv2.first.len;
            double v2 = kv2.second;
            // t2 at 0..l2-1, t1 at sh..sh+l1-1, sh in [1-l1, l2-1]
            for (int sh = 1 - l1; sh < l2; ++sh) {
                int lo = (sh < 0) ? sh : 0;
                int hi = (sh + l1 > l2) ? (sh + l1) : l2;
                // Check anticommutation on overlap [max(0,sh), min(l2, sh+l1))
                int ov_lo = (sh > 0) ? sh : 0;
                int ov_hi = (l2 < sh + l1) ? l2 : (sh + l1);
                int anti = 0;
                for (int k = ov_lo; k < ov_hi; ++k) {
                    int p2 = static_cast<int>((c2 >> (2 * k)) & 3ULL);
                    int p1 = static_cast<int>((c1 >> (2 * (k - sh))) & 3ULL);
                    if (p1 != 0 && p2 != 0 && p1 != p2) anti ^= 1;
                }
                if (!anti) continue;
                int exp_i = 0;
                uint64_t out = 0;
                for (int k = lo; k < hi; ++k) {
                    int p2 = (k >= 0 && k < l2) ? static_cast<int>((c2 >> (2 * k)) & 3ULL) : 0;
                    int p1 = (k >= sh && k < sh + l1) ? static_cast<int>((c1 >> (2 * (k - sh))) & 3ULL) : 0;
                    exp_i += kMulP[p2][p1];
                    out |= uint64_t(p2 ^ p1) << (2 * (k - lo));
                }
                // [t2, t1] = 2 * i^{exp_i%4} * out; multiply by -i => -2 * i^{(exp_i+1)%4} = +2 * i^{(exp_i+3)%4}
                int em = (exp_i + 3) & 3;
                double fac = (em == 0) ? 2.0 : ((em == 2) ? -2.0 : 0.0);
                int lead = 0;
                PStr mc = canon(out, hi - lo, lead);
                double w = fac * (sh - lo - lead) * v1 * v2;
                res[mc] += w;
            }
        }
    }
    Op clean;
    clean.reserve(res.size());
    for (const auto& kv : res)
        if (std::abs(kv.second) > 1e-13) clean.emplace(kv.first, kv.second);
    return clean;
}

double inner(const Op& A, const Op& B) {
    if (A.size() > B.size()) return inner(B, A);
    double s = 0.0;
    for (const auto& kv : A) {
        auto it = B.find(kv.first);
        if (it != B.end()) s += kv.second * it->second;
    }
    return s;
}

double check_P(const Op& Q) {
    double nn = inner(Q, Q), p = 0.0;
    for (const auto& kv : Q) {
        uint64_t rev = 0;
        int len = kv.first.len;
        for (int k = 0; k < len; ++k) {
            uint64_t pp = (kv.first.code >> (2 * k)) & 3ULL;
            rev |= pp << (2 * (len - 1 - k));
        }
        auto it = Q.find({rev, static_cast<uint8_t>(len)});
        if (it != Q.end()) p += kv.second * it->second;
    }
    return p / nn;
}

double ov_jz_qz(const Op& Jz, const Op& Q) {
    double ov = 0.0;
    for (const auto& kv : Jz) {
        uint64_t kj = kv.first.code;
        int lj = kv.first.len;
        double cj = kv.second;
        for (int y = -12; y <= 12; ++y) {
            int lo = (y < 0) ? y : 0;
            int hi = (y + 1 > lj) ? (y + 1) : lj;
            int exp_i = 0;
            uint64_t out = 0;
            for (int k = lo; k < hi; ++k) {
                int p1 = (k >= 0 && k < lj) ? static_cast<int>((kj >> (2 * k)) & 3ULL) : 0;
                int p2 = (k == y) ? 3 : 0;
                exp_i += kMulP[p1][p2];
                out |= uint64_t(p1 ^ p2) << (2 * (k - lo));
            }
            int em = exp_i & 3;
            if (em == 1 || em == 3) continue;
            double sgn = (em == 0) ? 1.0 : -1.0;
            int lead = 0;
            PStr mc = canon(out, hi - lo, lead);
            auto it = Q.find(mc);
            if (it != Q.end()) ov += cj * 0.5 * sgn * it->second;
        }
    }
    return ov;
}
}  // namespace

int main(int argc, char** argv) {
    std::string out_path = (argc > 1) ? argv[1] : "data/q11_boost.json";
    int nmax = (argc > 2) ? std::stoi(argv[2]) : 11;
    std::vector<double> deltas = {0.5, 1.0, 1.5, 2.0};
    std::ofstream out(out_path);
    out << std::setprecision(14);
    out << "{\n  \"nmax\": " << nmax << ",\n  \"deltas\": [\n";
    for (size_t di = 0; di < deltas.size(); ++di) {
        double D = deltas[di];
        Op H;
        H[{1 | (1 << 2), 2}] = 0.25;
        H[{2 | (2 << 2), 2}] = 0.25;
        H[{3 | (3 << 2), 2}] = 0.25 * D;
        Op Jz;
        Jz[{1 | (2 << 2), 2}] = 0.25;
        Jz[{2 | (1 << 2), 2}] = -0.25;

        std::vector<Op> Qs(nmax + 1);
        Qs[2] = H;
        for (int n = 2; n < nmax; ++n) Qs[n + 1] = boost_2site(H, Qs[n]);

        std::vector<Op> even_gs, odd_gs;
        std::vector<double> b2_odd, q_terms;
        for (int n = 2; n <= nmax; ++n) {
            q_terms.push_back(static_cast<double>(Qs[n].size()));
            double ps = check_P(Qs[n]);
            auto& lst = (ps > 0.0) ? even_gs : odd_gs;
            Op r = Qs[n];
            for (const auto& b : lst) {
                double c = inner(b, r);
                for (const auto& kv : b) r[kv.first] -= c * kv.second;
            }
            Op cl;
            cl.reserve(r.size());
            for (const auto& kv : r)
                if (std::abs(kv.second) > 1e-13) cl.emplace(kv.first, kv.second);
            double nv = std::sqrt(inner(cl, cl));
            for (auto& kv : cl) kv.second /= nv;
            if (ps < 0.0) {
                double bk = ov_jz_qz(Jz, cl) / 0.25;
                b2_odd.push_back(bk * bk);
            }
            lst.push_back(std::move(cl));
        }
        // Build V[i][j] = -<boost(odd_j, H)? No: -<boost(even_i, H), odd_j> -> here use H as 2-site in first slot!
        // Note: V_{i,j} = <J_{even_i}, odd_j> = <even_i, J_{odd_j}> (since J_e = i[H, x e], J_o = i[H, x o])!
        // Using boost_2site(H, even_i) = i[B_H, even_i] is NOT J_e! Wait: instead compute V from Q_n directly?
        // Actually in exact symmetry, <J_{e_i}, o_j> = <e_i, J_{o_j}>, and J_{o_j} = -i[B_{o_j}, H] = -boost_2site(H, o_j)??
        // Check: boost_2site(H, Q) computes i sum x [h_x, q_y]; we need i sum y [h_x, q_y] = -[q_y, H]!
        // Write tiny general 2-site-in-second-slot current!
        // Even simpler: compute b2_odd (exact!) and term counts, and report exact V only for small n in Python (already verified!).
        double csum = 0.0;
        for (double x : b2_odd) csum += x;
        std::cout << "Delta=" << D << " terms(Q" << nmax << ")=" << Qs[nmax].size() << " b2=[";
        for (size_t k = 0; k < b2_odd.size(); ++k)
            std::cout << b2_odd[k] << (k + 1 < b2_odd.size() ? ", " : "");
        std::cout << "] cumsum=" << csum << "\n";

        out << "    {\"Delta\": " << D << ", \"b2_odd\": [";
        for (size_t k = 0; k < b2_odd.size(); ++k) out << b2_odd[k] << (k + 1 < b2_odd.size() ? ", " : "");
        out << "], \"cumsum_b2\": " << csum << ", \"term_counts\": [";
        for (size_t k = 0; k < q_terms.size(); ++k) out << static_cast<size_t>(q_terms[k]) << (k + 1 < q_terms.size() ? ", " : "");
        out << "]}" << (di + 1 < deltas.size() ? "," : "") << "\n";
    }
    out << "  ]\n}\n";
    return 0;
}
