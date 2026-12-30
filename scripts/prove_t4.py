#!/usr/bin/env python3
"""Theorem 4: SO(3)-covariant Lindblad linearity, exact N=2,3 formulas, and spin-current moments."""
from fractions import Fraction
import json
import math
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from _guard import refuse_optimize

refuse_optimize()

import sympy as sp
from flint import arb, ctx

ROOT = pathlib.Path(__file__).resolve().parents[1]

MUL_P = [
    [(1, 0), (1, 1), (1, 2), (1, 3)],
    [(1, 1), (1, 0), (1j, 3), (-1j, 2)],
    [(1, 2), (-1j, 3), (1, 0), (1j, 1)],
    [(1, 3), (1j, 2), (-1j, 1), (1, 0)],
]


def canon_s(s):
    i = 0
    n = len(s)
    while i < n and s[i] == 0:
        i += 1
    if i == n:
        return ()
    j = n - 1
    while s[j] == 0:
        j -= 1
    return s[i : j + 1]


def comm_shifted_exact(t1, t2, sh):
    l1, l2 = len(t1), len(t2)
    lo = min(0, sh)
    hi = max(l1, sh + l2)
    anti = 0
    for k in range(max(0, sh), min(l1, sh + l2)):
        p1, p2 = t1[k], t2[k - sh]
        if p1 != 0 and p2 != 0 and p1 != p2:
            anti ^= 1
    if anti == 0:
        return 0, None
    ph = 1
    out = [0] * (hi - lo)
    for k in range(lo, hi):
        p1 = t1[k] if 0 <= k < l1 else 0
        p2 = t2[k - sh] if sh <= k < sh + l2 else 0
        mp, pp = MUL_P[p1][p2]
        ph *= mp
        out[k - lo] = pp
    return 2 * ph, tuple(out)


def lindblad_exact_small():
    """Exact symbolic SO(3)-covariant Lindblad NESS for N=2 and N=3 (XXX, J1-J2, XXZ)."""
    G, J2, Del = sp.symbols("Gamma J2 Delta", positive=True)
    Del_r = sp.Symbol("Delta", real=True)
    J2_r = sp.Symbol("J2", real=True)
    G_r = sp.Symbol("Gamma", positive=True)

    I2 = sp.eye(2)
    sx = sp.Matrix([[0, 1], [1, 0]]) / 2
    sy = sp.Matrix([[0, -sp.I], [sp.I, 0]]) / 2
    sz = sp.Matrix([[1, 0], [0, -1]]) / 2
    S = [sx, sy, sz]
    P = [I2, sx * 2, sy * 2, sz * 2]

    def kron_list(mats):
        r = mats[0]
        for m in mats[1:]:
            r = sp.kronecker_product(r, m)
        return r

    # Check exact SO(3) covariance at N=2 for bias along ANY unit vector n = (nx, ny, nz)!
    nx, ny, nz = sp.symbols("nx ny nz", real=True)
    nvec = [nx, ny, nz]
    # Note: linear-response operator rho_1 = sum_k c_k B_k where B_k are Pauli strings.
    # For N=2, exact basis of rho_1 with bias along z (6 strings with total S^z=0, excluding I⊗I):
    #   S1z, S2z, X1Y2, Y1X2, X1X2, Y1Y2, Z1Z2 (actually 7 -> odd under spin flip: S1z, S2z, X1Y2, Y1X2 => only 4!)
    # Even better: verify FULL 15-element Pauli basis for N=2 with arbitrary unit vector n!
    H2 = sum((kron_list([S[a], S[a]]) for a in range(3)), sp.zeros(4, 4))
    # Source: G*(n.S1 - n.S2)
    # Build 15x15 matrix in Pauli basis (I, X, Y, Z) with Tr(B_i B_j)/4 = delta_{ij}
    basis2 = [(i, j) for i in range(4) for j in range(4) if (i, j) != (0, 0)]
    mats2 = [kron_list([P[i], P[j]]) for (i, j) in basis2]

    def pauli_coords2(M):
        return [sp.simplify(sp.trace(B * M) / 4) for B in mats2]

    L2 = sp.zeros(15, 15)
    for col, (b_idx, B) in enumerate(zip(basis2, mats2)):
        comm = -sp.I * (H2 * B - B * H2)
        diss_rate = (-G if b_idx[0] != 0 else 0) + (-G if b_idx[1] != 0 else 0)
        coords = pauli_coords2(comm)
        for row in range(15):
            L2[row, col] = coords[row] + (diss_rate if row == col else 0)
    # Source for bias n: rho_+ = (1 + mu n.S)/2 -> D_1(I/4) = G*(n.S1)/4, D_2(I/4) = -G*(n.S2)/4
    # Relative to I/4, src = G*(n.S1 - n.S2) = (G/2) * sum_a n_a (P_a⊗I - I⊗P_a)
    src2 = sp.zeros(15, 1)
    for a in range(3):
        src2[basis2.index((a + 1, 0))] = G * nvec[a] / 2
        src2[basis2.index((0, a + 1))] = -G * nvec[a] / 2
    from sympy.polys.matrices import DomainMatrix

    def fast_lusolve(M, rhs):
        dm = DomainMatrix.from_Matrix(M).to_field()
        dr = DomainMatrix.from_Matrix(rhs).to_field()
        dom = dm.domain.unify(dr.domain)
        return dm.convert_to(dom).lu_solve(dr.convert_to(dom)).to_Matrix()

    c2 = fast_lusolve(L2, -src2)
    # Steady spin current vector <j^a> = Tr(j^a rho_1)/4, j^a = eps_{abc} S1^b S2^c = (1/4) eps_{abc} P_b⊗P_c
    eps = [(0, 1, 2, 1), (1, 2, 0, 1), (2, 0, 1, 1), (2, 1, 0, -1), (0, 2, 1, -1), (1, 0, 2, -1)]
    jvec2 = []
    for a in range(3):
        ja = sp.zeros(1, 1)
        ja = sum((sgn * kron_list([S[b], S[c]]) for (aa, b, c, sgn) in eps if aa == a), sp.zeros(4, 4))
        rho1 = sum((c2[k] * mats2[k] for k in range(15)), sp.zeros(4, 4))
        jvec2.append(sp.simplify(sp.trace(ja * rho1) / 4))
    # Verify jvec2[a] == j2(Gamma) * n_a for ALL a=0,1,2!
    j2_expr = sp.simplify(jvec2[2].subs({nx: 0, ny: 0, nz: 1}))
    so3_cov_err = [sp.simplify(jvec2[a] - j2_expr * nvec[a]) for a in range(3)]
    Deff2_expr = sp.simplify(2 * (2 - 1) * j2_expr)

    # Exact N=2 XXZ formula with Delta!
    H2_xxz = kron_list([sx, sx]) + kron_list([sy, sy]) + Del_r * kron_list([sz, sz])
    L2_xxz = sp.zeros(15, 15)
    for col, (b_idx, B) in enumerate(zip(basis2, mats2)):
        comm = -sp.I * (H2_xxz * B - B * H2_xxz)
        diss_rate = (-G if b_idx[0] != 0 else 0) + (-G if b_idx[1] != 0 else 0)
        coords = pauli_coords2(comm)
        for row in range(15):
            L2_xxz[row, col] = coords[row] + (diss_rate if row == col else 0)
    src2_z = src2.subs({nx: 0, ny: 0, nz: 1})
    c2_xxz = fast_lusolve(L2_xxz, -src2_z)
    jz_op = kron_list([sx, sy]) - kron_list([sy, sx])
    j2_xxz = sp.simplify(sp.trace(jz_op * sum((c2_xxz[k] * mats2[k] for k in range(15)), sp.zeros(4, 4))) / 4)
    Deff2_xxz = sp.simplify(2 * j2_xxz)

    # Exact N=3 XXX + J2 + Delta in the S^z=0, spin-flip-odd Pauli subspace!
    # For N=3, spin-flip flips X->X, Y->-Y, Z->-Z? Better: rotation by pi around X sends X->X, Y->-Y, Z->-Z (odd parity under R_x(pi)!).
    # Total S^z=0 operators preserve #X+#Y even (Wait: [Q^z, P] = 0 means equal #sigma^+ and #sigma^-, i.e., in Pauli basis
    # closed under {I, Z} and pairs of {X, Y}: actually use sparse commutator directly on Pauli strings for N=3!).
    def build_N3_exact(H_expr_fn, include_j2=False):
        def mul_str(s1, s2):
            ph = 1
            out = []
            for a, b in zip(s1, s2):
                mp, pp = MUL_P[a][b]
                ph *= mp
                out.append(pp)
            return ph, tuple(out)

        # H_terms: list of (coeff, tuple of length 3)
        H_terms = H_expr_fn()
        def liouv_comm(b):
            res = {}
            for hc, ht in H_terms:
                p1, m1 = mul_str(ht, b)
                p2, _ = mul_str(b, ht)
                if p1 == p2:
                    continue
                d = int(round((-1j * (complex(p1) - complex(p2))).real))
                if d != 0:
                    res[m1] = sp.expand(res.get(m1, sp.Integer(0)) + hc * d)
            return {k: v for k, v in res.items() if v != 0}

        # BFS from {(3,0,0), (0,0,3)}
        seen = [(3, 0, 0), (0, 0, 3)]
        idx = {(3, 0, 0): 0, (0, 0, 3): 1}
        q = [(3, 0, 0), (0, 0, 3)]
        adj = {}
        while q:
            cur = q.pop(0)
            nxt = liouv_comm(cur)
            adj[cur] = nxt
            for k in nxt:
                if k not in idx:
                    idx[k] = len(seen)
                    seen.append(k)
                    q.append(k)
        dim = len(seen)
        M = sp.zeros(dim, dim)
        for col, b in enumerate(seen):
            diss = (-G if b[0] != 0 else 0) + (-G if b[2] != 0 else 0)
            M[col, col] = diss
            for k, v in adj[b].items():
                M[idx[k], col] += v
        src = sp.zeros(dim, 1)
        src[idx[(3, 0, 0)]] = G / 2
        src[idx[(0, 0, 3)]] = -G / 2
        sol = fast_lusolve(M, -src)
        j_nn = sp.cancel((sol[idx[(1, 2, 0)]] - sol[idx[(2, 1, 0)]]) / 4)
        j_nnn = sp.Integer(0)
        if (1, 0, 2) in idx and (2, 0, 1) in idx:
            j_nnn = sp.cancel((sol[idx[(1, 0, 2)]] - sol[idx[(2, 0, 1)]]) / 4)
        j_tot = sp.cancel(j_nn + J2_r * j_nnn) if (include_j2 and (1, 0, 2) in idx) else j_nn
        Deff = sp.factor(2 * (3 - 1) * j_tot)
        j_end = sp.cancel(G * (sp.Rational(1, 2) - sol[idx[(3, 0, 0)]]) / 2)
        return dim, Deff, j_tot, j_end

    def H3_xxx():
        return [
            (sp.Rational(1, 4), (1, 1, 0)), (sp.Rational(1, 4), (2, 2, 0)), (sp.Rational(1, 4), (3, 3, 0)),
            (sp.Rational(1, 4), (0, 1, 1)), (sp.Rational(1, 4), (0, 2, 2)), (sp.Rational(1, 4), (0, 3, 3)),
        ]

    def H3_xxz():
        return [
            (sp.Rational(1, 4), (1, 1, 0)), (sp.Rational(1, 4), (2, 2, 0)), (Del_r / 4, (3, 3, 0)),
            (sp.Rational(1, 4), (0, 1, 1)), (sp.Rational(1, 4), (0, 2, 2)), (Del_r / 4, (0, 3, 3)),
        ]

    def H3_j1j2():
        return H3_xxx() + [
            (J2_r / 4, (1, 0, 1)), (J2_r / 4, (2, 0, 2)), (J2_r / 4, (3, 0, 3)),
        ]

    dim3_xxx, Deff3_xxx, j3_xxx, j3_end = build_N3_exact(H3_xxx, False)
    dim3_xxz, Deff3_xxz, j3_xxz, _ = build_N3_exact(H3_xxz, False)
    dim3_j1j2, Deff3_j1j2, j3_j1j2, j3_j1j2_end = build_N3_exact(H3_j1j2, True)

    # Check exact #5068 lower bound formula at Gamma = 1 (and Gamma = 0.5, 2.0)
    # Note: #5068 bound is asymptotic liminf D_eff(N) / log(N) >= (1/Gamma + 2*Gamma)/9
    ctx.dps = 80
    g1 = arb(1)
    deff2_g1 = float(sp.N(Deff2_expr.subs(G, 1), 30))
    deff3_g1 = float(sp.N(Deff3_xxx.subs(G, 1), 30))
    # Cross-check N=3 XXX at Delta=1 matches XXZ at Delta=1 and J1J2 at J2=0!
    d3_xxz_match = sp.simplify(Deff3_xxz.subs(Del_r, 1) - Deff3_xxx) == 0
    d3_j1j2_match = sp.simplify(Deff3_j1j2.subs(J2_r, 0) - Deff3_xxx) == 0
    d2_xxz_match = sp.simplify(Deff2_xxz.subs(Del_r, 1) - Deff2_expr) == 0

    return {
        "so3_cov_err_N2_zero": bool(all(e == 0 for e in so3_cov_err)),
        "Deff_N2_XXX": str(sp.factor(Deff2_expr)),
        "Deff_N2_XXZ": str(sp.factor(Deff2_xxz)),
        "Deff_N2_XXZ_delta_independent": bool(sp.diff(Deff2_xxz, Del_r) == 0),
        "Deff_N3_XXX": str(sp.factor(Deff3_xxx)),
        "Deff_N3_XXZ": str(sp.factor(Deff3_xxz)),
        "Deff_N3_J1J2": str(sp.factor(Deff3_j1j2)),
        "N3_krylov_dim_XXX": dim3_xxx,
        "N3_krylov_dim_XXZ": dim3_xxz,
        "N3_krylov_dim_J1J2": dim3_j1j2,
        "Deff_N2_XXX_G1": deff2_g1,
        "Deff_N3_XXX_G1": deff3_g1,
        "continuity_N3_XXX": bool(sp.simplify(j3_xxx - j3_end) == 0),
        "continuity_N3_J1J2": bool(sp.simplify(j3_j1j2 - j3_j1j2_end) == 0),
        "N2_xxz_matches_xxx": bool(d2_xxz_match),
        "N3_xxz_matches_xxx": bool(d3_xxz_match),
        "N3_j1j2_matches_xxx": bool(d3_j1j2_match),
        "bound_5068_asym_slope_G1": float((arb(1) + arb(2)) / arb(9)),
    }


def spin_current_moments_exact():
    """Exact thermodynamic spin-current autocorrelation moments m_0, m_2, m_4, m_6 and Krylov b_1, b_2, b_3."""
    Del, J2 = sp.symbols("Delta J2")

    def comm_sym(A, B):
        res = {}
        for t1, c1 in A.items():
            l1 = len(t1)
            for t2, c2 in B.items():
                l2 = len(t2)
                for sh in range(1 - l2, l1):
                    d, m = comm_shifted_exact(t1, t2, sh)
                    if d != 0:
                        mc = canon_s(m)
                        # d is ±2j -> i*d is ∓2 integer!
                        fac = int(round((1j * d).real))
                        val = sp.expand(fac * c1 * c2)
                        res[mc] = sp.expand(res.get(mc, sp.Integer(0)) + val)
        return {k: v for k, v in res.items() if v != 0}

    def inner_sym(A, B):
        if len(A) > len(B):
            A, B = B, A
        s = sp.Integer(0)
        for k, v in A.items():
            if k in B:
                s += v * B[k]
        return sp.expand(s)

    def boost_sym(Q, H):
        res = {}
        for t1, c1 in H.items():
            l1 = len(t1)
            for t2, c2 in Q.items():
                l2 = len(t2)
                for sh in range(1 - l1, l2):
                    d, m = comm_shifted_exact(t2, t1, sh)
                    if d != 0:
                        lead = 0
                        while m[lead] == 0:
                            lead += 1
                        end = len(m) - 1
                        while m[end] == 0:
                            end -= 1
                        mc = m[lead : end + 1]
                        lo = min(0, sh)
                        fac = int(round((-1j * d).real))
                        w = sp.expand(fac * (sh - lo - lead) * c1 * c2)
                        res[mc] = sp.expand(res.get(mc, sp.Integer(0)) + w)
        return {k: v for k, v in res.items() if v != 0}

    # H = sum (S_j^x S_{j+1}^x + S_j^y S_{j+1}^y + Del S_j^z S_{j+1}^z) + J2 sum S_j.S_{j+2}
    H = {
        (1, 1): sp.Rational(1, 4),
        (2, 2): sp.Rational(1, 4),
        (3, 3): Del / 4,
        (1, 0, 1): J2 / 4,
        (2, 0, 2): J2 / 4,
        (3, 0, 3): J2 / 4,
    }
    Sz = {(3,): sp.Rational(1, 2)}
    # Exact thermodynamic spin current J_z = i[H, sum_j j S_j^z] = sum_j j_{j,j+1} + 2 J2 sum_j j_{j,j+2}!
    # Verify on open 6-site chain: i[h_{0,2}, 0*S_0^z + 2*S_2^z] = 2 * j_{0,2} = J2/2 * (X_0 Y_2 - Y_0 X_2)!
    Jz = {
        (1, 2): sp.Rational(1, 4),
        (2, 1): sp.Rational(-1, 4),
        (1, 0, 2): J2 / 2,
        (2, 0, 1): -J2 / 2,
    }

    # Lanczos / Krylov iteration: L(O) = i[H, O] (Hermitian operator inner product -> real coeffs with i!)
    # Note: for Hermitian O, L(O) = i[H, O] is Hermitian! Our comm_sym computes i[H, O]!
    # C(t) = <Jz, e^{i L t} Jz> = sum_{n=0}^inf (-1)^n m_{2n} t^{2n} / (2n)! where m_{2n} = <L^n Jz, L^n Jz>!
    m0 = sp.factor(inner_sym(Jz, Jz))
    L1 = comm_sym(H, Jz)
    m2 = sp.factor(inner_sym(L1, L1))
    L2 = comm_sym(H, L1)
    m4 = sp.factor(inner_sym(L2, L2))
    # Compute L3 only for 1-parameter slices (XXX+J2 and XXZ) to keep symbolic expansion instant!
    def krylov_slice(H_s, Jz_s, steps=3):
        ms = [sp.factor(inner_sym(Jz_s, Jz_s))]
        cur = Jz_s
        bs = []
        v_prev = {}
        b_prev = sp.Integer(0)
        v_cur = {k: sp.simplify(v / sp.sqrt(ms[0])) for k, v in Jz_s.items()}
        for s in range(steps):
            cur = comm_sym(H_s, cur)
            ms.append(sp.factor(inner_sym(cur, cur)))
            w = comm_sym(H_s, v_cur)
            if s > 0:
                # L(O) = i[H, O] is skew-symmetric in the Hermitian Hilbert-Schmidt inner product:
                # <v_0, L v_1> = -<L v_0, v_1> = -b_1, so orthogonalization adds +b_prev * v_prev!
                for k, pv in v_prev.items():
                    w[k] = sp.simplify(w.get(k, sp.Integer(0)) + b_prev * pv)
                w = {k: v for k, v in w.items() if v != 0}
            b2 = sp.factor(inner_sym(w, w))
            bs.append(b2)
            v_prev = v_cur
            b_prev = sp.sqrt(b2)
            v_cur = {k: sp.simplify(v / b_prev) for k, v in w.items()}
        return ms, bs

    H_xxx = {(1, 1): sp.Rational(1, 4), (2, 2): sp.Rational(1, 4), (3, 3): sp.Rational(1, 4)}
    Jz_xxx = {(1, 2): sp.Rational(1, 4), (2, 1): sp.Rational(-1, 4)}
    ms_xxx, b2_xxx = krylov_slice(H_xxx, Jz_xxx, steps=3)

    H_xxz = {(1, 1): sp.Rational(1, 4), (2, 2): sp.Rational(1, 4), (3, 3): Del / 4}
    Jz_xxz = {(1, 2): sp.Rational(1, 4), (2, 1): sp.Rational(-1, 4)}
    ms_xxz, b2_xxz = krylov_slice(H_xxz, Jz_xxz, steps=3)

    # Check exact Hankel identity b1^2 = m2/m0, b2^2 = m4/m2 - m2/m0 (wait: (m0 m4 - m2^2)/(m0 m2))!
    hankel_err_1 = sp.simplify(b2_xxz[0] - ms_xxz[1] / ms_xxz[0])
    hankel_err_2 = sp.simplify(b2_xxz[1] - (ms_xxz[0] * ms_xxz[2] - ms_xxz[1] ** 2) / (ms_xxz[0] * ms_xxz[1]))

    # Check exact XXX numerical values at Delta=1, J2=0
    xxx_match = all(sp.simplify(ms_xxz[i].subs(Del, 1) - ms_xxx[i]) == 0 for i in range(4))
    # Also evaluate J1-J2 at J2 = 1/4, 1/2, 1
    j1j2_vals = {}
    for j2s, j2r in [("0", sp.Integer(0)), ("1/4", sp.Rational(1, 4)), ("1/2", sp.Rational(1, 2)), ("1", sp.Integer(1))]:
        m0_v = sp.simplify(m0.subs({Del: 1, J2: j2r}))
        m2_v = sp.simplify(m2.subs({Del: 1, J2: j2r}))
        m4_v = sp.simplify(m4.subs({Del: 1, J2: j2r}))
        b1_v = sp.simplify(m2_v / m0_v)
        b2_v = sp.simplify((m0_v * m4_v - m2_v**2) / (m0_v * m2_v))
        j1j2_vals[j2s] = {
            "m0": str(m0_v), "m2": str(m2_v), "m4": str(m4_v),
            "b1_sq": str(b1_v), "b2_sq": str(b2_v),
            "b1": float(sp.sqrt(b1_v)), "b2": float(sp.sqrt(b2_v)),
        }

    return {
        "m0_poly": str(m0),
        "m2_poly": str(m2),
        "m4_poly": str(m4),
        "xxz_m0_m2_m4_m6": [str(x) for x in ms_xxz],
        "xxz_b1sq_b2sq_b3sq": [str(x) for x in b2_xxz],
        "xxx_m0_m2_m4_m6": [str(x) for x in ms_xxx],
        "xxx_b1sq_b2sq_b3sq": [str(x) for x in b2_xxx],
        "j1j2_values": j1j2_vals,
        "hankel_b1_exact": bool(hankel_err_1 == 0),
        "hankel_b2_exact": bool(hankel_err_2 == 0),
        "xxz_at_1_matches_xxx": bool(xxx_match),
        "m0_j2_zero_is_1_8": bool(sp.simplify(m0.subs({Del: 1, J2: 0}) - sp.Rational(1, 8)) == 0),
    }


def main():
    lnd = lindblad_exact_small()
    mom = spin_current_moments_exact()
    cpp_path = ROOT / "data" / "lindblad_t4.json"
    cpp = json.loads(cpp_path.read_text()) if cpp_path.exists() else None
    checks = {
        "so3_cov_N2_zero": lnd["so3_cov_err_N2_zero"],
        "N2_xxz_delta_indep": lnd["Deff_N2_XXZ_delta_independent"],
        "N2_xxz_matches_xxx": lnd["N2_xxz_matches_xxx"],
        "N3_xxz_matches_xxx": lnd["N3_xxz_matches_xxx"],
        "N3_j1j2_matches_xxx": lnd["N3_j1j2_matches_xxx"],
        "continuity_N3_XXX": lnd["continuity_N3_XXX"],
        "continuity_N3_J1J2": lnd["continuity_N3_J1J2"],
        "hankel_b1_exact": mom["hankel_b1_exact"],
        "hankel_b2_exact": mom["hankel_b2_exact"],
        "xxz_moments_at_1_match_xxx": mom["xxz_at_1_matches_xxx"],
        "m0_xxx_is_1_8": mom["m0_j2_zero_is_1_8"],
    }
    res = {
        "theorem": "T4_SO3_Lindblad_and_Current_Moments",
        "lindblad_exact": lnd,
        "spin_current_moments": mom,
        "cpp_lindblad_sparse": cpp,
        "checks": checks,
        "checked_by_calculation": bool(all(checks.values())),
    }
    out = ROOT / "data" / "results_t4.json"
    out.write_text(json.dumps(res, indent=2, sort_keys=True) + "\n")
    print(f"T4 checked_by_calculation = {res['checked_by_calculation']}")
    for k, v in checks.items():
        print(f"  {k}: {v}")
    if not res["checked_by_calculation"]:
        sys.exit(1)


if __name__ == "__main__":
    main()
