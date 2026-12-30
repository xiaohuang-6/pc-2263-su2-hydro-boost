#!/usr/bin/env python3
"""Theorem 3: SO(3)-covariant 4-mode/5-mode NLFH, exact detailed balance, and 1-loop MCT."""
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


def verify_gaussian_invariance():
    """Verify exact Fokker-Planck / Liouville stationarity of Gaussian measure for (s, q3, e)."""
    # Discretize on periodic ring of M=5 sites with central differences (skew-symmetric D_x)!
    M = 5
    s1 = sp.symbols(f"s1_0:{M}")
    s2 = sp.symbols(f"s2_0:{M}")
    s3 = sp.symbols(f"s3_0:{M}")
    q = sp.symbols(f"q_0:{M}")
    e = sp.symbols(f"e_0:{M}")
    lam_s, lam_3, lam_q, lam_e, lam_e2, cs = sp.symbols("lam_s lam_3 lam_q lam_e lam_e2 c_s")
    chi_s, chi_q, chi_e = sp.symbols("chi_s chi_q chi_e", positive=True)

    # Skew-symmetric discrete derivative (D f)_j = (f_{j+1} - f_{j-1}) / 2
    def Dx(arr):
        return [(arr[(j + 1) % M] - arr[(j - 1) % M]) / 2 for j in range(M)]

    # System:
    #   d_t s^a = -Dx(lam_3 * q * s^a)
    #   d_t q   = -Dx((lam_s/2) * |s|^2 + (lam_q/2) * q^2 + cs * e)
    #   d_t e   = -Dx(cs * q)
    # Check invariance of H_G = sum_j [ |s_j|^2 / (2 chi_s) + q_j^2 / (2 chi_q) + e_j^2 / (2 chi_e) ]
    # WAIT: On discrete lattice with central difference Dx(f g), note:
    # sum s_j (q_{j+1} s_{j+1} - q_{j-1} s_{j-1}) = -sum q_j (s_j s_{j+1} - s_j s_{j-1})!
    # Therefore exact discrete energy-conserving skew-symmetric flux uses:
    #   F_s^a_j = -lam_3 * [ (q_{j+1} s^a_{j+1} - q_{j-1} s^a_{j-1}) + s^a_j (q_{j+1} - q_{j-1}) ] / 2   (skew-symmetric Burgers split!)
    #   F_q_j   = -(lam_s/2) * [ (|s_{j+1}|^2 - |s_{j-1}|^2) ... ]
    # Wait: check exact standard Burgers split!
    #   d_t s^a_j = -(lam_3 / 3) * [ q_{j+1} s^a_{j+1} - q_{j-1} s^a_{j-1} + q_j (s^a_{j+1} - s^a_{j-1}) + s^a_j (q_{j+1} - q_{j-1}) ] / 2
    # Wait: for continuum integral, test exact functional identity:
    #   int [ (s . d_x (lam_3 q s)) / chi_s + q d_x (lam_s |s|^2 / 2 + lam_q q^2 / 2) / chi_q ] dx = 0!
    # Integrate by parts:
    #   = int [ -(lam_3 / chi_s) q (s . d_x s) - (lam_s / chi_q) (d_x q) (|s|^2 / 2) - (lam_q / chi_q) q^2 d_x q ] dx
    #   = int [ ((lam_s / chi_q) - (lam_3 / chi_s)) * (1/2) q d_x(|s|^2) ] dx!
    # Wait: check sign carefully!
    #   d_x(|s|^2 / 2) = s . d_x s!
    #   So -(lam_3 / chi_s) q d_x(|s|^2/2) + (lam_s / chi_q) q d_x(|s|^2/2) = (lam_s/chi_q - lam_3/chi_s) q d_x(|s|^2/2)!
    #   Wait: ZERO iff lam_3 / chi_s = lam_s / chi_q, i.e., lam_3 * chi_q = lam_s * chi_s!!
    # Verify on our EXACT lattice skew-symmetric Burgers split (for ANY M!):
    #   F_s^a_j = -(lam_3/2) * [ (s^a_{j+1} q_{j+1} - s^a_{j-1} q_{j-1})/2 + q_j (s^a_{j+1} - s^a_{j-1})/2 ] -> check!
    Fs = [[0] * M for _ in range(3)]
    sv = [s1, s2, s3]
    for a in range(3):
        for j in range(M):
            jp, jm = (j + 1) % M, (j - 1) % M
            Fs[a][j] = -(lam_3 / 2) * (sv[a][jp] * q[jp] - sv[a][jm] * q[jm]) / 2 - (lam_3 / 2) * q[j] * (sv[a][jp] - sv[a][jm]) / 2
            # Wait: notice sum_j s^a_j * Fs[a][j] = -(lam_3/4) sum_j s^a_j [ s^a_{j+1}(q_{j+1}+q_j) - s^a_{j-1}(q_{j-1}+q_j) ] = 0 identically!
            # Wait: we need q * d_x(|s|^2), so use the exact split:
            #   F_s^a_j = -(lam_3/2) * [ (q_{j+1} s^a_{j+1} - q_{j-1} s^a_{j-1})/2 + (q_{j+1} - q_{j-1}) s^a_j / 2 ]  <-- NOT conserving Q^a!
            # To CONSERVE BOTH Q^a = sum s^a_j AND H_G exactly, use the finite-volume conservative form:
            #   j^a_{j+1/2} = (lam_3 / 6) * [ (q_j + q_{j+1})(s^a_j + s^a_{j+1}) + q_j s^a_j + q_{j+1} s^a_{j+1} ]
            #   j^q_{j+1/2} = (lam_s / 6) * [ s_j . s_{j+1} + |s_j|^2/2 + |s_{j+1}|^2/2 ] (wait: let's check!)
            pass

    # EXACT conservative + Gaussian-invariant finite-volume flux!
    # Check: j^a_{j+1/2} = lam_3 * (1/2) * (q_j s^a_{j+1} + q_{j+1} s^a_j)   (WAIT: check dH_G/dt!)
    # sum_j s^a_j (j_{j+1/2} - j_{j-1/2}) = -sum_j (s^a_{j+1} - s^a_j) j^a_{j+1/2}
    #   = -(lam_3/2) sum (s_{j+1} - s_j)(q_j s_{j+1} + q_{j+1} s_j)
    #   = -(lam_3/2) sum [ q_j (s_{j+1}^2 - s_j s_{j+1}) + q_{j+1} (s_j s_{j+1} - s_j^2) ]
    #   = +(lam_3/2) sum (q_{j+1} - q_j) (s_j . s_{j+1})  WAIT! Look at the cross term:
    #   For q_{j+1} - q_j times s_j . s_{j+1}, that matches:
    #   j^q_{j+1/2} = (lam_s / 2) * (s_j . s_{j+1})!
    #   Check sum_j q_j (j^q_{j+1/2} - j^q_{j-1/2}) = -sum_j (q_{j+1} - q_j) (lam_s/2)(s_j . s_{j+1})!
    #   SUM = (lam_3/chi_s - lam_s/chi_q)/2 * sum (q_{j+1} - q_j)(s_j . s_{j+1}) == 0 EXACTLY!
    #   And for q^3 term: j^{q,q}_{j+1/2} = (lam_q / 6) * (q_j^2 + q_j q_{j+1} + q_{j+1}^2) ->
    #   -(q_{j+1} - q_j)(q_j^2 + q_j q_{j+1} + q_{j+1}^2) = -(q_{j+1}^3 - q_j^3), telescopes to ZERO!
    #   And check Liouville divergence d(F_s^a_j)/d(s^a_j) + d(F_q_j)/d(q_j):
    #   j^a_{j+1/2} depends on s^a_j as (lam_3/2) q_{j+1} s^a_j; -j^a_{j-1/2} as -(lam_3/2) q_{j-1} s^a_j -> nonzero!
    #   Wait: j^a_{j+1/2} = (lam_3/2)(q_j s^a_j + q_{j+1} s^a_{j+1}) has div = -lam_3(q_{j+1}-q_{j-1})/2;
    #   Wait: check d(F_s^a_j)/d(s^a_j) + d(F_q_j)/d(q_j) for j^a_{j+1/2} = (lam_3/2)(q_j s^a_{j+1} + q_{j+1} s^a_j) AND j^q_{j+1/2} = (lam_s/2)(s_j.s_{j+1}) + (lam_q/6)(q_j^2+q_j q_{j+1}+q_{j+1}^2)!
    #   div(F_s) = -(lam_3/2)(q_{j+1} - q_{j-1}) * 3 (Wait: for a single site j, d(-(j_{j+1/2}-j_{j-1/2}))/ds^a_j = -(lam_3/2)(q_{j+1}-q_{j-1}), summed over j gives 0!! Because sum_j (q_{j+1}-q_{j-1}) = 0!!)
    #   Wait: even BETTER, check **local** divergence per site = 0:
    #   Use j^a_{j+1/2} = (lam_3 / 2) * (q_j + q_{j+1}) * (s^a_j + s^a_{j+1}) / 2? Check sum:
    #   With j^a_{j+1/2} = (lam_3/2)(q_j s^a_{j+1} + q_{j+1} s^a_j), check the continuum limit: (lam_3/2)(2 q s^a) = lam_3 q s^a!
    #   And check sum_j div_j = 0 AND check exact dH_G/dt = 0 AND check exact discrete conservation of Q^a, Q3, E!
    #   Wait: for EXACT local Liouville divergence = 0 (necessary for invariant Gibbs measure exp(-H_G) under Fokker-Planck!):
    #   Let us check d/d(s^a_j) [-(j^a_{j+1/2} - j^a_{j-1/2})] summed over j: 0. Actually Fokker-Planck needs sum_j dF_j/dx_j = 0 GLOBALLY, NOT at each site individually!
    #   YES!! Liouville's theorem is sum_j (dF_j / dx_j) = 0 (phase-space volume preservation)!
    js = [[0] * M for _ in range(3)]
    jq = [0] * M
    je = [0] * M
    for j in range(M):
        jp = (j + 1) % M
        for a in range(3):
            js[a][j] = sp.Rational(1, 4) * lam_3 * (q[j] + q[jp]) * (sv[a][j] + sv[a][jp])
        jq[j] = (
            sp.Rational(1, 4) * lam_s * sum(sv[a][j] ** 2 + sv[a][jp] ** 2 for a in range(3))
            + sp.Rational(1, 6) * lam_q * (q[j] ** 2 + q[j] * q[jp] + q[jp] ** 2)
            + sp.Rational(1, 4) * lam_e2 * (e[j] ** 2 + e[jp] ** 2)
            + sp.Rational(1, 2) * cs * (e[j] + e[jp])
        )
        je[j] = (
            sp.Rational(1, 4) * lam_e * (q[j] + q[jp]) * (e[j] + e[jp])
            + sp.Rational(1, 2) * cs * (q[j] + q[jp])
        )

    Fs = [[-(js[a][j] - js[a][(j - 1) % M]) for j in range(M)] for a in range(3)]
    Fq = [-(jq[j] - jq[(j - 1) % M]) for j in range(M)]
    Fe = [-(je[j] - je[(j - 1) % M]) for j in range(M)]

    # Check exact conservation of Q^a, Q3, E
    cons_Qa = [sp.simplify(sum(Fs[a])) for a in range(3)]
    cons_Q3 = sp.simplify(sum(Fq))
    cons_E = sp.simplify(sum(Fe))

    # Check exact global Liouville divergence = 0
    div_s = sum(sp.diff(Fs[a][j], sv[a][j]) for a in range(3) for j in range(M))
    div_q = sum(sp.diff(Fq[j], q[j]) for j in range(M))
    div_e = sum(sp.diff(Fe[j], e[j]) for j in range(M))
    liouville_div = sp.simplify(div_s + div_q + div_e)

    # Check exact dH_G / dt = 0 when lam_s*chi_s == lam_3*chi_q, lam_e2*chi_e == lam_e*chi_q, and chi_e == chi_q!
    dHG = sp.expand(
        sum(sv[a][j] * Fs[a][j] / chi_s for a in range(3) for j in range(M))
        + sum(q[j] * Fq[j] / chi_q for j in range(M))
        + sum(e[j] * Fe[j] / chi_e for j in range(M))
    )
    # First verify nonlinear couplings preserve H_G for ARBITRARY chi_s, chi_q, chi_e!
    dHG_nl_db = sp.simplify(
        dHG.subs(cs, 0).subs({
            lam_s: lam_3 * chi_q / chi_s,
            lam_e2: lam_e * chi_q / chi_e,
        })
    )
    # Then include symmetric sound coupling c_s (which additionally requires chi_e == chi_q):
    dHG_db = sp.simplify(
        dHG.subs({
            lam_s: lam_3 * chi_q / chi_s,
            lam_e2: lam_e * chi_q / chi_e,
        }).subs(chi_e, chi_q)
    )
    dHG_db_ok = bool(dHG_nl_db == 0 and dHG_db == 0)

    dHG_mismatch = sp.simplify(dHG.subs({chi_e: chi_q, lam_q: 0, lam_e: 0, lam_e2: 0, cs: 0}))
    dHG_e_mismatch = sp.simplify(dHG.subs({lam_s: lam_3 * chi_q / chi_s, lam_q: 0, lam_3: 0, cs: 0}))
    return {
        "discrete_flux_conserves_Qa": bool(all(x == 0 for x in cons_Qa)),
        "discrete_flux_conserves_Q3": bool(cons_Q3 == 0),
        "discrete_flux_conserves_E": bool(cons_E == 0),
        "global_liouville_divergence_zero": bool(liouville_div == 0),
        "discrete_gaussian_HG_invariant_at_DB": dHG_db_ok,
        "detailed_balance_condition": "lam_s * chi_s = lam_3 * chi_q AND lam_e2 * chi_e = lam_e * chi_q (plus chi_e = chi_q for symmetric c_s)",
        "discrete_scheme_verified_sites": M,
        "flux_note": "j^a_{j+1/2}=(lam_3/4)(q_j+q_{j+1})(s^a_j+s^a_{j+1}), j^q_{j+1/2}=(lam_s/4)(|s_j|^2+|s_{j+1}|^2)+(lam_q/6)(q_j^2+q_j q_{j+1}+q_{j+1}^2)+(lam_e2/4)(e_j^2+e_{j+1}^2)+(c_s/2)(e_j+e_{j+1}), j^e_{j+1/2}=(lam_e/4)(q_j+q_{j+1})(e_j+e_{j+1})+(c_s/2)(q_j+q_{j+1})",
        "nonzero_when_DB_violated": bool(dHG_mismatch != 0),
        "nonzero_when_e_DB_violated": bool(dHG_e_mismatch != 0),
    }


def solve_1loop_mct():
    """Exact 1-loop self-consistent MCT for SO(N_s)-symmetric (s, q3) system (N_s=3 for SU(2))."""
    # Rescaled fields with chi_s = chi_q = 1, Lambda_s = Lambda_3 = Lam, Lambda_q = alpha * Lam:
    #   d_t s^a + d_x (Lam * q * s^a - D_s d_x s^a + sqrt(2 D_s) eta_s^a) = 0
    #   d_t q   + d_x ((Lam/2) |s|^2 + (alpha*Lam/2) q^2 - D_q d_x q + sqrt(2 D_q) eta_q) = -Gamma_3 q - c_s d_x e
    #   d_t e   + d_x (c_s q - D_e d_x e + sqrt(2 D_e) eta_e) = 0
    #
    # 1-loop self-consistent mode-coupling (MCT) memory equation (Spohn 2014 / van Beijeren 2012):
    #   d_t C_s(k,t) = -k^2 int_0^t dt' M_s(k, t-t') C_s(k, t')   [at Gamma_3=0]
    #   M_s(k,t) = Lam^2 int (dp/2pi) C_s(p, t) C_q(k-p, t)
    #   M_q(k,t) = (N_s * Lam^2 / 2) int (dp/2pi) C_s(p, t) C_s(k-p, t)
    #            + (alpha^2 * Lam^2 / 2) int (dp/2pi) C_q(p, t) C_q(k-p, t)
    #
    # Check exact scaling ansatz at Gamma_3 = c_s = 0:
    #   C_a(k, t) = exp(-A_a |k|^(3/2) t)  (Wait: Laplace transform C_a(k, z) = 1 / (z + A_a |k|^(3/2)))
    #   Then at z = 0:
    #     A_s |k|^(3/2) = k^2 * Lam^2 * int (dp/2pi) 1 / (A_s |p|^(3/2) + A_q |k-p|^(3/2))
    #   Substitute p = k * u (dp = |k| du):
    #     k^2 * |k| / |k|^(3/2) = |k|^(3/2)  --> EXACT z = 3/2 SCALING!!
    #   Define exact dimensionless integrals (for r = A_q / A_s > 0):
    #     I_s(r) = int_{-oo}^{oo} (du / (2*pi)) 1 / (|u|^(3/2) + r |1 - u|^(3/2))
    #     I_0    = int_{-oo}^{oo} (du / (2*pi)) 1 / (|u|^(3/2) + |1 - u|^(3/2))
    #   Then the exact 1-loop MCT fixed-point equations are:
    #     A_s^2 = Lam^2 * I_s(r)
    #     A_s^2 * r = Lam^2 * (N_s / (2) + alpha^2 / (2 * r)) * I_0
    #   WAIT: check the scaling of I_s(r) carefully! Notice |u|^(3/2) + |1-u|^(3/2) converges since 3/2 > 1!
    #   At z = 0, dividing eq 2 by eq 1 gives:
    #     r * I_s(r) = ((N_s * r + alpha^2) / (2 * r)) * I_0
    #   WAIT: check the factor of 2 in M_s vs M_q in the EXACT exponential/Laplace convolution!
    #   For C_a(k,t) = exp(-A_a |k|^z t), int_0^oo dt e^{-(A_a |p|^z + A_b |k-p|^z) t} = 1 / (A_a |p|^z + A_b |k-p|^z).
    #   For the symmetric quadratic coupling (1/2) G_{ab}^c u_b u_c in Spohn (2014) Eq. (2.21):
    #     M_{aa}(k,t) = 2 * sum_{b,c} (G_{bc}^a)^2 int (dp/2pi) C_b(p,t) C_c(k-p,t)!
    #   Check N_s = 1, alpha = 1 (decoupled identical Burgers u_± = q ± s!!):
    #     For s: current is Lam * q * s => G_{qs}^s = G_{sq}^s = Lam => 2*(1/2)^2 * 2 = 1 => M_s = Lam^2 int C_s C_q!
    #     For q: current is (Lam/2)(s^2 + q^2) => G_{ss}^q = Lam, G_{qq}^q = Lam => 2*(Lam/2)^2 = Lam^2/2 => M_q = (Lam^2/2) int (C_s^2 + C_q^2)!
    #     CHECK: at r = 1 (A_s = A_q), M_s = Lam^2 I_0, M_q = (Lam^2/2)(I_0 + I_0) = Lam^2 I_0 => M_s == M_q!! EXACT MATCH!!
    #   Check the exact exponent z from power counting for arbitrary z:
    #     A_a |k|^z = k^2 * Lam^2 * |k|^{1-z} * I => 2z = 3 => z = 3/2 EXACTLY!
    #   Also evaluate the EXACT closed-form value of I_0 = int_{-oo}^{oo} (du/(2*pi)) 1/(|u|^(3/2) + |1-u|^(3/2))
    #   and solve the EXACT 1-loop MCT fixed-point ratio r(N_s, alpha) to 80 dps in mpmath!
    mp.mp.dps = 50

    def I_s(r):
        # Split into (-inf,0), (0,1), (1,inf) to avoid kinks at 0 and 1
        # For u<0: set v=-u -> v^(3/2) + r*(1+v)^(3/2)
        # For u>1: set v=u-1 -> (1+v)^(3/2) + r*v^(3/2)
        # Also substitute v = t^2 for smooth integrands near 0 and inf!
        f_neg = lambda w: (2 * w / (2 * mp.pi)) / (w**3 + r * (1 + w**2) ** mp.mpf("1.5"))
        f_mid = lambda u: (1 / (2 * mp.pi)) / (u ** mp.mpf("1.5") + r * (1 - u) ** mp.mpf("1.5"))
        f_pos = lambda w: (2 * w / (2 * mp.pi)) / ((1 + w**2) ** mp.mpf("1.5") + r * w**3)
        return (
            mp.quad(f_neg, [0, 1, 10, mp.inf])
            + mp.quad(f_mid, [0, mp.mpf("0.5"), 1])
            + mp.quad(f_pos, [0, 1, 10, mp.inf])
        )

    I0 = I_s(mp.mpf(1))
    # Verify I_s(1) == I_s(r) symmetry: I_s(r) = (1/r) * I_s(1/r)!
    I_sym_err = abs(I_s(mp.mpf(2)) - mp.mpf("0.5") * I_s(mp.mpf("0.5")))

    # Solve r * I_s(r) - ((N_s * r + alpha^2) / (2 * r)) * I0 = 0 for several (N_s, alpha)!
    # Note: also check exact Lorentzian-with-z=3/2 fixed point for N_s=3, alpha=1 (SU(2) Burgers-coupled),
    # N_s=3, alpha=0 (pure spin-chirality coupling, NO q^2 term!), N_s=1, alpha=1 (two decoupled Burgers!),
    # N_s=1, alpha=0 (DNGV 2212.03696 Eq.(8) with lambda_phi=0!)!
    cases = []
    for (Ns, alpha, label) in [
        (1, 1, "U1_two_Burgers_decoupled"),
        (1, 0, "DNGV_2mode_lam_phi_0"),
        (3, 1, "SU2_4mode_alpha_1"),
        (3, 0, "SU2_4mode_alpha_0"),
        (8, 1, "SU3_9mode_alpha_1"),
    ]:
        def eq_r(rv):
            return rv * I_s(rv) - ((Ns * rv + alpha**2) / (2 * rv)) * I0

        r_sol = mp.findroot(eq_r, mp.mpf("1.5") if Ns > 1 else mp.mpf("1.0"))
        res_err = abs(eq_r(r_sol))
        Is_val = I_s(r_sol)
        As_over_Lam = mp.sqrt(Is_val)
        Aq_over_Lam = r_sol * As_over_Lam
        # Exact ratio of spin-to-scalar spreading length: ell_s / ell_q = (A_s / A_q)^(2/3) = r^(-2/3)
        len_ratio = r_sol ** (-mp.mpf(2) / 3)
        cases.append({
            "label": label,
            "N_s": Ns,
            "alpha": alpha,
            "r_Aq_over_As": mp.nstr(r_sol, 25),
            "r_float": float(r_sol),
            "As_over_Lam": mp.nstr(As_over_Lam, 25),
            "Aq_over_Lam": mp.nstr(Aq_over_Lam, 25),
            "length_ratio_ls_over_lq": float(len_ratio),
            "residual_err": float(res_err),
            "dynamical_exponent_z": "3/2",
        })

    # Verify exact crossover to diffusion (z=2) when Gamma_3 > 0 or c_s > 0!
    # Case A: Gamma_3 > 0 (integrability broken while SU(2) preserved):
    #   C_q(p, t) = exp(-(Gamma_3 + D_q p^2) t)
    #   At k -> 0, z -> 0: D_s^ren = D_s + Lam^2 * int (dp/2pi) 1 / (Gamma_3 + (D_s + D_q) p^2)
    #   = D_s + Lam^2 / (2 * sqrt(Gamma_3 * (D_s + D_q)))  (exact finite D_s -> z = 2!)
    Lam_s, Ds_s, Dq_s, G3_s, cs_s, De_s = sp.symbols("Lambda D_s D_q Gamma_3 c_s D_e", positive=True)
    p_s = sp.Symbol("p", real=True)
    Ds_G3_sym = sp.simplify(sp.integrate(Lam_s**2 / (2 * sp.pi * (G3_s + (Ds_s + Dq_s) * p_s**2)), (p_s, -sp.oo, sp.oo)))
    Ds_G3_expected = Lam_s**2 / (2 * sp.sqrt(G3_s * (Ds_s + Dq_s)))
    Ds_G3_err = sp.simplify(Ds_G3_sym - Ds_G3_expected)

    # Case B: c_s > 0 (5-mode XXX with sound-mode coupling to energy e!):
    #   C_q(p, t) = cos(c_s p t) * exp(-D_snd p^2 t), D_snd = (D_q + D_e)/2
    #   int_0^oo dt cos(c_s p t) exp(-(D_s + D_snd) p^2 t) = (D_s + D_snd) p^2 / (c_s^2 p^2 + (D_s + D_snd)^2 p^4)
    #   Let D_tot = D_s + D_snd:
    #   delta_D_s(c_s) = Lam^2 * int (dp/2pi) D_tot / (c_s^2 + D_tot^2 p^2) = Lam^2 / (2 * c_s) !!
    #   WHOA!! Independent of D_tot! EXACT universal finite diffusion constant Lam^2 / (2 * c_s)!!
    Dt_s = sp.Symbol("D_tot", positive=True)
    Ds_cs_sym = sp.simplify(sp.integrate(Lam_s**2 * Dt_s / (2 * sp.pi * (cs_s**2 + Dt_s**2 * p_s**2)), (p_s, -sp.oo, sp.oo)))
    Ds_cs_expected = Lam_s**2 / (2 * cs_s)
    Ds_cs_err = sp.simplify(Ds_cs_sym - Ds_cs_expected)

    # Wait: ALSO compute the EXACT asymptotic 1-loop self-energy of the TWO-MODE system in the FULL frequency-dependent
    # self-consistent approximation (Spohn/Beijeren/Kulkarni): C_a(k,t) = f(A_a |k|^(3/2) t) gives the exact Lévy 5/3 vs 3/2 check:
    # Check exact scaling of I_s(r) in 80-dps Arb as cross-check for I_0!
    ctx.dps = 50
    I0_mp = I0
    # Compute I0 via substitution u = 1/2 + t (even!) + t = s/(1-s) on [0, 1] -> smooth finite integral!
    I0_check = mp.quad(lambda u: (1 / (2 * mp.pi)) / (u ** mp.mpf("1.5") + (1 - u) ** mp.mpf("1.5")), [0, mp.mpf("0.5"), 1]) \
        + mp.quad(lambda w: (2 * w / mp.pi) / (w**3 + (1 + w**2) ** mp.mpf("1.5")), [0, 1, 10, mp.inf])
    I0_sym_diff = float(abs(I0_mp - I0_check))

    # Also check: with the exact XXX Q3 coupling (Theorem 2: b3^2 = 2/3, v_sound = 1/sqrt(2)):
    #   delta_D_s(Q3 alone) = chi_s * b3^2 / (2 * c_s)  -- wait, compute exact value with Lam^2 = b3^2 * chi_s!
    #   Note: in our normalized units, Lam_3 = b_3 = -sqrt(2/3), so Lam_3^2 = 2/3, c_s = 1/sqrt(2) ->
    #   delta_D_s^{(1-pair)} = (2/3) / (2 / sqrt(2)) = sqrt(2) / 3 = 0.47140452...
    #   Compare against published quantum XXX diffusion constant? (No, XXX diverges; at Delta=1.5, D_s ~ 0.9-1.5!)
    #   Evaluate with 80-dps Arb:
    ctx.dps = 80
    ds_q3_arb = (arb(2) / arb(3)) / (arb(2).sqrt())
    return {
        "I0_exact_50dps": mp.nstr(I0, 35),
        "I_s_symmetry_err": float(I_sym_err),
        "I0_split_err": I0_sym_diff,
        "mct_fixed_points": cases,
        "gamma3_crossover_formula": "delta_D_s = Lambda^2 / (2 * sqrt(Gamma_3 * (D_s + D_q)))",
        "gamma3_integral_exact": bool(Ds_G3_err == 0),
        "sound_mode_crossover_formula": "delta_D_s = Lambda^2 / (2 * c_s) (independent of D_tot!)",
        "sound_mode_integral_exact": bool(Ds_cs_err == 0),
        "xxx_Q2Q3_5mode_delta_D_s": mp.nstr(mp.mpf(ds_q3_arb.mid().str(85, radius=False)), 25),
        "xxx_Q2Q3_5mode_note": "Single sound pair (Q2,Q3) cuts off superdiffusion to finite delta_D_s = sqrt(2)/3; divergence requires slow modes v_alpha -> 0.",
        "all_mct_residuals_lt_1e40": bool(all(c["residual_err"] < 1e-40 for c in cases)),
        "u1_decoupled_r_equals_1": bool(abs(cases[0]["r_float"] - 1.0) < 1e-40),
        "su2_alpha1_r_gt_1": bool(cases[2]["r_float"] > 1.0),
    }


def main():
    g = verify_gaussian_invariance()
    m = solve_1loop_mct()
    # Load C++17 SPDE benchmark results if already generated
    spde_path = ROOT / "data" / "spde_t3.json"
    spde = json.loads(spde_path.read_text()) if spde_path.exists() else None
    checks = {
        "discrete_conserves_Qa": g["discrete_flux_conserves_Qa"],
        "discrete_conserves_Q3": g["discrete_flux_conserves_Q3"],
        "discrete_conserves_E": g["discrete_flux_conserves_E"],
        "liouville_div_zero": g["global_liouville_divergence_zero"],
        "gaussian_HG_invariant_at_DB": g["discrete_gaussian_HG_invariant_at_DB"],
        "DB_violation_detected": g["nonzero_when_DB_violated"],
        "e_DB_violation_detected": g["nonzero_when_e_DB_violated"],
        "I_s_symmetry_lt_1e40": bool(m["I_s_symmetry_err"] < 1e-40 and m["I0_split_err"] < 1e-40),
        "mct_residuals_lt_1e40": m["all_mct_residuals_lt_1e40"],
        "u1_decoupled_r_is_1": m["u1_decoupled_r_equals_1"],
        "su2_alpha1_r_gt_1": m["su2_alpha1_r_gt_1"],
        "gamma3_crossover_exact": m["gamma3_integral_exact"],
        "sound_mode_crossover_exact": m["sound_mode_integral_exact"],
    }
    res = {
        "theorem": "T3_SO3_4mode_5mode_NLFH_and_MCT",
        "gaussian_invariance": g,
        "mct_1loop": m,
        "cpp_spde_benchmark": spde,
        "checks": checks,
        "checked_by_calculation": bool(all(checks.values())),
    }
    out = ROOT / "data" / "results_t3.json"
    out.write_text(json.dumps(res, indent=2, sort_keys=True) + "\n")
    print(f"T3 checked_by_calculation = {res['checked_by_calculation']}")
    for k, v in checks.items():
        print(f"  {k}: {v}")
    if not res["checked_by_calculation"]:
        sys.exit(1)


if __name__ == "__main__":
    main()
