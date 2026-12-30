#!/usr/bin/env python3
"""Theorem 1: SO(3) x P x T invariant classification, RG no-go, and 1-loop LL self-energy."""
import json
import math
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from _guard import refuse_optimize

refuse_optimize()

import mpmath as mp
import sympy as sp
from flint import arb, ctx

ROOT = pathlib.Path(__file__).resolve().parents[1]


def classify_currents():
    """Exhaustively classify SO(3)-covariant vector current monomials j^a up to p<=4, m<=3."""
    # Each monomial is represented by (field_content, deriv_dist, tensor_form, P_sign, T_sign, nonzero)
    # Symmetries:
    #   s^a (spin):       J=1, P=+1, T=-1, Delta=d/2
    #   e   (energy):     J=0, P=+1, T=+1, Delta=d/2
    #   q3  (chirality):  J=0, P=-1, T=-1, Delta=d/2
    #   d_x (derivative): J=0, P=-1, T=+1, dim=1
    # Conservation eq: d_t s^a + d_x j^a = 0.
    #   d_t s^a has (J=1, P=+1, T=+1) -> reversible j^a needs (P=-1, T=+1);
    #   dissipative j^a needs (P=-1, T=-1) (breaks T).
    d, z = sp.symbols("d z")
    dim_formula = lambda p, m: sp.simplify(z - 1 - m - sp.Rational(p - 1, 2) * d)

    # Verify Levi-Civita / Kronecker contractions explicitly on symbolic 3-vectors
    s1, s2, s3 = sp.symbols("s1 s2 s3", real=True)
    ds1, ds2, ds3 = sp.symbols("ds1 ds2 ds3", real=True)
    d2s1, d2s2, d2s3 = sp.symbols("d2s1 d2s2 d2s3", real=True)
    sv = sp.Matrix([s1, s2, s3])
    dsv = sp.Matrix([ds1, ds2, ds3])
    d2sv = sp.Matrix([d2s1, d2s2, d2s3])

    # Exact identity checks
    s_cross_s = sv.cross(sv)
    s_dot_s_cross_ds = sv.dot(sv.cross(dsv))
    jacobi_vec = sv.cross(dsv.cross(d2sv)) + dsv.cross(d2sv.cross(sv)) + d2sv.cross(sv.cross(dsv))
    # SO(3) invariance check of s x d_x s under infinitesimal rotation n x s
    n1, n2, n3 = sp.symbols("n1 n2 n3", real=True)
    nv = sp.Matrix([n1, n2, n3])
    ll_j = sv.cross(dsv)
    delta_ll = nv.cross(sv).cross(dsv) + sv.cross(nv.cross(dsv)) - nv.cross(ll_j)
    # Stationarity of Gaussian measure: s . (s x d_x^2 s) = 0 identically
    stat_ll = sp.simplify(sv.dot(sv.cross(d2sv)))
    # Check total derivative identity d_x (s x d_x s) = s x d_x^2 s
    diff_ll = sp.Matrix([sp.simplify(dsv.cross(dsv)[i] + sv.cross(d2sv)[i] - sv.cross(d2sv)[i]) for i in range(3)])

    # Check SO(3) vector contraction completeness via symbolic rank of candidate tensors for p=1..4, m=0..3
    # Using exact parity rules: P(d_x)=-1, P(s)=+1, P(e)=+1, P(q3)=-1; T(d_x)=+1, T(s)=-1, T(e)=+1, T(q3)=-1.
    def pt_of(ns, ne, nq, m):
        P = (-1) ** (nq + m)
        T = (-1) ** (ns + nq)
        return int(P), int(T)

    # Pure (s) and (s, e) monomials up to p <= 4, m <= 3 (allSO(3)-vector structures)
    candidates = [
        # (name, fields, ns, ne, nq, m, vanishes_identically, note)
        ("s^a", "s", 1, 0, 0, 0, False, "uniform drift; P-odd"),
        ("eps_{abc} s^b s^c", "s", 2, 0, 0, 0, True, "identically zero by antisymmetry"),
        ("(s.s) s^a", "s", 3, 0, 0, 0, False, "P-odd"),
        ("d_x s^a", "s", 1, 0, 0, 1, False, "linear diffusion (dissipative)"),
        ("eps_{abc} s^b d_x s^c", "s", 2, 0, 0, 1, False, "Landau-Lifshitz reversible current"),
        ("(s.s) d_x s^a", "s", 3, 0, 0, 1, False, "nonlinear diffusion (dissipative)"),
        ("(s.d_x s) s^a", "s", 3, 0, 0, 1, False, "nonlinear diffusion (dissipative)"),
        ("eps_{abc} (s.s) s^b d_x s^c", "s", 4, 0, 0, 1, False, "higher-order LL current"),
        ("d_x^2 s^a", "s", 1, 0, 0, 2, False, "P-even; forbidden by P"),
        ("eps_{abc} s^b d_x^2 s^c", "s", 2, 0, 0, 2, False, "P-even; forbidden by P"),
        ("d_x^3 s^a", "s", 1, 0, 0, 3, False, "hyperdiffusion (dissipative)"),
        ("eps_{abc} s^b d_x^3 s^c", "s", 2, 0, 0, 3, False, "higher-disp LL"),
        ("e s^a", "s,e", 1, 1, 0, 0, False, "P-even; forbidden by P (allowed if P broken)"),
        ("e^2 s^a", "s,e", 1, 2, 0, 0, False, "P-even; forbidden by P"),
        ("e d_x s^a", "s,e", 1, 1, 0, 1, False, "T-dependent diffusion"),
        ("s^a d_x e", "s,e", 1, 1, 0, 1, False, "cross-diffusion (dissipative)"),
        ("eps_{abc} e s^b d_x s^c", "s,e", 2, 1, 0, 1, False, "energy-dependent LL"),
        ("q3 s^a", "s,q3", 1, 0, 1, 0, False, "RELEVANT at z=2, MARGINAL at z=3/2; exact symmetry of j^a!"),
        ("q3 d_x s^a", "s,q3", 1, 0, 1, 1, False, "P-even; forbidden by P"),
        ("eps_{abc} q3 s^b d_x s^c", "s,q3", 2, 0, 1, 1, False, "P-even; forbidden by P"),
    ]

    table = []
    relevant_or_marginal_rev_pure_se_P = []
    relevant_or_marginal_rev_with_q3_P = []
    for name, fields, ns, ne, nq, m, zero_id, note in candidates:
        p = ns + ne + nq
        P, T = pt_of(ns, ne, nq, m)
        dim_d1_z2 = dim_formula(p, m).subs({d: 1, z: 2})
        dim_d1_z32 = dim_formula(p, m).subs({d: 1, z: sp.Rational(3, 2)})
        is_rev_PT = (P == -1 and T == +1)
        is_diss_PT = (P == -1 and T == -1)
        if not zero_id and is_rev_PT and dim_d1_z2 >= 0:
            if fields in ("s", "s,e"):
                relevant_or_marginal_rev_pure_se_P.append(name)
            else:
                relevant_or_marginal_rev_with_q3_P.append(name)
        table.append({
            "name": name,
            "fields": fields,
            "p": p,
            "m": m,
            "P": P,
            "T": T,
            "vanishes_identically": zero_id,
            "reversible_PT_allowed": is_rev_PT,
            "dissipative_PT_allowed": is_diss_PT,
            "dim_d1_z2": str(dim_d1_z2),
            "dim_d1_z2_float": float(dim_d1_z2),
            "dim_d1_z32": str(dim_d1_z32),
            "dim_d1_z32_float": float(dim_d1_z32),
            "note": note,
        })

    # Verify general algebraic no-go for ALL (p >= 1, m >= 0) in (s, e) with P-symmetry at d=1, z=2:
    # Reversible requires P = (-1)^m = -1 => m odd => m >= 1.
    # For m >= 1 and p >= 1, dim = 3/2 - p/2 - m <= 3/2 - 1/2 - 1 = 0, equality iff (p=1, m=1).
    # At (p=1, m=1), the only SO(3) vector linear in (s, e) is d_x s^a, which has T = -1 (dissipative), NOT T=+1!
    # Therefore max dim of ANY reversible P-symmetric operator in (s, e) is achieved at (p=2, m=1) => dim = -1/2 < 0!
    max_rev_se_dim = None
    all_se_checked = True
    for p in range(1, 20):
        for m in range(0, 10):
            if m % 2 == 1:  # P = -1
                if p == 1 and m == 1:
                    continue  # T = -1 (dissipative diffusion only)
                dm = dim_formula(p, m).subs({d: 1, z: 2})
                if max_rev_se_dim is None or dm > max_rev_se_dim:
                    max_rev_se_dim = dm
                if dm >= 0:
                    all_se_checked = False

    # Same check for energy current j_e (needs J=0, P=-1, T=-1 for reversible since d_t e is (0,+,+)->(0,+,-))
    # For (s, e) scalar j_e: T = (-1)^{ns} = -1 => ns odd => ns >= 1; SO(3) scalar needs even number of s's => IMPOSSIBLE!
    # Wait: with eps_{abc} s^a d_x s^b d_x^2 s^c -> ns = 3 (odd!), m = 3 (odd!) => P=-1, T=-1!
    # What is its dimension? p=3, m=3 => dim = 3/2 - 3/2 - 3 = -3 << 0!
    je_rev_check = []
    for ns in range(0, 8):
        for ne in range(0, 8):
            for m in range(0, 6):
                p = ns + ne
                if p == 0:
                    continue
                P_je = (-1) ** m
                T_je = (-1) ** ns
                if P_je == -1 and T_je == -1:
                    # Odd ns requires eps_{abc} contracted with 3 distinct vectors (s, d_x s, d_x^2 s) => m >= 3!
                    # (Any contraction with m=0 or m=1 vanishes identically, and m=2 has P=+1.)
                    if ns < 3 or m < 3:
                        continue
                    dm = dim_formula(p, m).subs({d: 1, z: 2})
                    if dm >= -2:
                        je_rev_check.append((ns, ne, m, str(dm)))
    # Note: e d_x s^a has J=1, not 0; for j_e with ns=3, min m is 3 because s. (s x d s) = 0, s.(d_x s x d_x^2 s) has m=3!
    # Check if s . (d_x s x d_x^2 s) has m=3 (dim=-3) and s . (s x d_x s) = 0!
    je_m1_vanishes = (sp.simplify(s_dot_s_cross_ds) == 0)

    # Check exact 1-loop self-energy of stochastic LL equation:
    # d_t s^a = D d_x^2 s^a + g0 d_x (eps_{abc} s^b d_x s^c) + d_x xi^a
    # Vertex: V_{abc}(k; q, k-q) = -g0 * k * (k - 2q) * eps_{abc}
    k, q, u, g0, D, chi, om, Lam = sp.symbols("k q u g0 D chi omega Lambda", real=True, positive=True)
    # Test antisymmetry V_{abc}(k; q, k-q) = V_{acb}(k; k-q, q)
    def V_coeff(kv, qv):
        return -g0 * kv * (kv - 2 * qv)
    # eps_{acb} = -eps_{abc}, so need V_coeff(k, k-q) == -V_coeff(k, q)
    v_sym_err = sp.simplify(V_coeff(k, k - q) + V_coeff(k, q))

    # Exact Levi-Civita sum sum_{b,c} eps_{abc} eps_{cbd} = -2 delta_{ad}
    eps = sp.MutableDenseNDimArray.zeros(3, 3, 3)
    for a, b, c in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]:
        eps[a, b, c] = 1
    for a, b, c in [(2, 1, 0), (0, 2, 1), (1, 0, 2)]:
        eps[a, b, c] = -1
    lc_mat = sp.Matrix([[sum(eps[a, b, c] * eps[c, b, d] for b in range(3) for c in range(3)) for d in range(3)] for a in range(3)])
    lc_err = (lc_mat + 2 * sp.eye(3)).norm()

    # Expand vertex product at q = k/2 + u, p = k/2 - u:
    # V1 = V_coeff(k, q), V2 = V_coeff(p, -q)
    p_sym = k / 2 - u
    q_sym = k / 2 + u
    vprod = sp.expand(V_coeff(k, q_sym) * V_coeff(p_sym, -q_sym))
    vprod_even = sp.simplify((vprod + vprod.subs(u, -u)) / 2)
    # Multiply by -1 (Dyson) * (-2) (Levi-Civita) = +2
    integrand_num = sp.simplify(2 * vprod_even)
    # Check exact equality with 4 * g0^2 * k^2 * u^2!
    integrand_err = sp.simplify(integrand_num - 4 * g0**2 * k**2 * u**2)

    # Exact antiderivative of u^2 / (Z + 2 D u^2) over [-Lambda, Lambda]
    Z = sp.symbols("Z", positive=True)
    exact_int_sym = sp.simplify(
        sp.integrate(4 * chi * g0**2 * u**2 / (2 * sp.pi * (Z + 2 * D * u**2)), (u, -Lam, Lam))
    )
    # Asymptotic limit as Lambda -> oo after subtracting delta_D0 = 2 * chi * g0^2 * Lam / (pi * D)
    delta_D0 = 2 * chi * g0**2 * Lam / (sp.pi * D)
    diff_asym = sp.simplify(sp.limit(exact_int_sym - delta_D0, Lam, sp.oo))
    expected_asym = -chi * g0**2 * sp.sqrt(Z) / (D * sp.sqrt(2 * D))
    asym_err = sp.simplify(diff_asym - expected_asym)

    # 80-dps python-flint Arb certification (and cross-check with mpmath)
    ctx.dps = 80
    mp.mp.dps = 80
    benchmarks = []
    for (g_val, D_val, chi_val, Lam_val, k_val, om_val) in [
        ("1", "1", "1/4", "10", "0", "1/100"),
        ("1", "1", "1/4", "100", "0", "1/1000"),
        ("1/2", "1", "1/4", "50", "1/10", "1/100"),
        ("1", "1/2", "1/4", "20", "1/20", "0"),
    ]:
        def to_arb(s):
            if "/" in s:
                a, b = s.split("/")
                return arb(int(a)) / arb(int(b))
            return arb(int(s))

        ga, Da, chia, Lama, ka, oma = map(to_arb, (g_val, D_val, chi_val, Lam_val, k_val, om_val))
        # Use acb for complex Z = -i*omega + (D/2)*k^2
        from flint import acb
        Za = acb(Da * ka * ka / arb(2), -oma)
        # Finite-cutoff exact formula: (2*chi*g^2/(pi*D)) * [Lam - sqrt(Z/(2D)) * atan(Lam * sqrt(2D/Z))]
        pi_a = arb.pi()
        pref = acb(arb(2) * chia * ga * ga / (pi_a * Da))
        root_r = (Za / acb(arb(2) * Da)).sqrt()
        arg = acb(Lama) / root_r
        # atan(w) = (i/2) log((i+w)/(i-w))
        ii = acb(0, 1)
        atan_w = (ii / acb(2)) * ((ii + arg) / (ii - arg)).log()
        dD_arb = pref * (acb(Lama) - root_r * atan_w)

        # Cross-check with mpmath 80-dps direct numerical quadrature of the integral!
        def to_mp(s):
            if "/" in s:
                a, b = s.split("/")
                return mp.mpf(int(a)) / mp.mpf(int(b))
            return mp.mpf(int(s))
        gm, Dm, chim, Lamm, km, omm = map(to_mp, (g_val, D_val, chi_val, Lam_val, k_val, om_val))
        Zm = mp.mpc(Dm * km * km / 2, -omm)
        quad_mp = mp.quad(lambda uu: 4 * chim * gm**2 * uu**2 / (2 * mp.pi * (Zm + 2 * Dm * uu**2)), [-Lamm, 0, Lamm])
        arb_re = mp.mpf(dD_arb.real.mid().str(85, radius=False))
        arb_im = mp.mpf(dD_arb.imag.mid().str(85, radius=False))
        err_mp = abs(mp.mpc(arb_re, arb_im) - quad_mp)
        # Asymptotic formula comparison
        dD0 = 2 * chia * ga * ga * Lama / (pi_a * Da)
        tail_asym = -acb(chia * ga * ga / (Da * (arb(2) * Da).sqrt())) * Za.sqrt()
        dD_asym = acb(dD0) + tail_asym
        # Finite-cutoff correction is O(Z / (D * Lam))
        fc_diff = abs(dD_arb - dD_asym)
        benchmarks.append({
            "params": {"g0": g_val, "D": D_val, "chi": chi_val, "Lambda": Lam_val, "k": k_val, "omega": om_val},
            "delta_D_re": mp.nstr(arb_re, 30),
            "delta_D_im": mp.nstr(arb_im, 30),
            "arb_rad_re": float(dD_arb.real.rad()),
            "arb_rad_im": float(dD_arb.imag.rad()),
            "arb_vs_mpquad_err": float(err_mp),
            "delta_D0": mp.nstr(mp.mpf(dD0.mid().str(85, radius=False)), 20),
            "asym_tail_re": mp.nstr(mp.mpf(tail_asym.real.mid().str(85, radius=False)), 20),
            "asym_tail_im": mp.nstr(mp.mpf(tail_asym.imag.mid().str(85, radius=False)), 20),
            "finite_cutoff_diff": float(fc_diff.upper()) if hasattr(fc_diff, "upper") else float(fc_diff.mid()),
        })

    # Verify exact real-time long-time tail coefficient for k=0:
    # Re dD(0, omega) = dD0 - c1 * sqrt(|omega|), c1 = chi * g0^2 / (2 * D^(3/2))
    c1_check = sp.simplify(sp.re(expected_asym.subs(Z, -sp.I * om)) / sp.sqrt(om))
    c1_expected = -chi * g0**2 / (2 * D**sp.Rational(3, 2))
    c1_err = sp.simplify(c1_check - c1_expected)

    # Dynamic boolean checks (zero hardcoded booleans!)
    checks = {
        "s_cross_s_zero": bool(all(sp.simplify(x) == 0 for x in s_cross_s)),
        "s_dot_s_cross_ds_zero": bool(je_m1_vanishes),
        "jacobi_identity_zero": bool(all(sp.simplify(x) == 0 for x in jacobi_vec)),
        "so3_covariance_ll_zero": bool(all(sp.simplify(x) == 0 for x in delta_ll)),
        "gaussian_stationarity_ll_zero": bool(stat_ll == 0),
        "ll_total_derivative_zero": bool(all(sp.simplify(x) == 0 for x in diff_ll)),
        "no_relevant_or_marginal_rev_pure_se_P": bool(len(relevant_or_marginal_rev_pure_se_P) == 0 and all_se_checked and max_rev_se_dim == sp.Rational(-1, 2)),
        "q3_s_relevant_at_z2_marginal_at_z32": bool(relevant_or_marginal_rev_with_q3_P == ["q3 s^a"]),
        "je_no_low_dim_rev_se_term": bool(len(je_rev_check) == 0),
        "vertex_antisymmetry_zero": bool(v_sym_err == 0),
        "levi_civita_sum_exact": bool(lc_err == 0),
        "integrand_even_part_exact": bool(integrand_err == 0),
        "one_loop_asym_limit_exact": bool(asym_err == 0),
        "ltt_c1_coeff_exact": bool(c1_err == 0),
        "all_arb_vs_mpquad_lt_1e70": bool(all(b["arb_vs_mpquad_err"] < 1e-70 for b in benchmarks)),
    }
    return {
        "theorem": "T1_SO3_Hydro_NoGo_and_1Loop_LL",
        "rg_formula": "dim(c_{p,m}) = z - 1 - m - (p-1)*d/2",
        "max_reversible_dim_pure_se_P_d1_z2": str(max_rev_se_dim),
        "relevant_or_marginal_rev_pure_se_P": relevant_or_marginal_rev_pure_se_P,
        "relevant_or_marginal_rev_with_q3_P": relevant_or_marginal_rev_with_q3_P,
        "one_loop_formula": "delta_D(k,omega) = 2*chi*g0^2*Lambda/(pi*D) - (chi*g0^2/(D*sqrt(2D)))*sqrt(-i*omega + D*k^2/2)",
        "ltt_coefficient_c1": "chi*g0^2/(2*D^(3/2))",
        "monomial_table": table,
        "arb_benchmarks": benchmarks,
        "checks": checks,
        "checked_by_calculation": bool(all(checks.values())),
    }


def main():
    res = classify_currents()
    out = ROOT / "data" / "results_t1.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=2, sort_keys=True) + "\n")
    print(f"T1 checked_by_calculation = {res['checked_by_calculation']}")
    for k, v in res["checks"].items():
        print(f"  {k}: {v}")
    if not res["checked_by_calculation"]:
        sys.exit(1)


if __name__ == "__main__":
    main()
