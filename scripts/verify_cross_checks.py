#!/usr/bin/env python3
"""Independent cross-checker verifying C++17 outputs against SymPy / 80-dps Arb / #5068 bound."""
import json
import math
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from _guard import refuse_optimize

refuse_optimize()

ROOT = pathlib.Path(__file__).resolve().parents[1]


def run_checks(data_dir: pathlib.Path = None):
    if data_dir is None:
        data_dir = ROOT / "data"
    t1 = json.loads((data_dir / "results_t1.json").read_text())
    t2 = json.loads((data_dir / "results_t2.json").read_text())
    t3 = json.loads((data_dir / "results_t3.json").read_text())
    t4 = json.loads((data_dir / "results_t4.json").read_text())
    t5 = json.loads((data_dir / "results_t5.json").read_text())
    cq = json.loads((data_dir / "cpp_quad_t1_t3.json").read_text())
    q11 = json.loads((data_dir / "q11_boost.json").read_text())
    spde = json.loads((data_dir / "spde_t3.json").read_text())
    lnd = json.loads((data_dir / "lindblad_t4.json").read_text())
    cl = json.loads((data_dir / "classical_t5.json").read_text())

    checks = {}
    metrics = {}

    # 0. All theorem scripts dynamically passed
    for name, d in [("t1", t1), ("t2", t2), ("t3", t3), ("t4", t4), ("t5", t5)]:
        checks[f"{name}_checked_by_calculation"] = bool(d.get("checked_by_calculation") is True and all(d["checks"].values()))

    # 1. C++17 GL64 quadrature vs 80-dps Arb for T1 1-loop LL integral
    max_t1_err = 0.0
    for b, cb in zip(t1["arb_benchmarks"], cq["t1_benchmarks"]):
        er = abs(float(b["delta_D_re"]) - cb["re"])
        ei = abs(float(b["delta_D_im"]) - cb["im"])
        rel = max(er, ei) / max(1.0, abs(cb["re"]), abs(cb["im"]))
        if rel > max_t1_err:
            max_t1_err = rel
    metrics["t1_arb_vs_cpp_max_rel_err"] = max_t1_err
    checks["t1_arb_matches_cpp_gl64"] = bool(max_t1_err < 1e-12)

    # 2. C++17 GL64 MCT I0 and fixed-point ratios vs 50-dps mpmath
    i0_err = abs(float(t3["mct_1loop"]["I0_exact_50dps"]) - cq["mct_I0"])
    max_mct_err = i0_err
    for pyc, cpc in zip(t3["mct_1loop"]["mct_fixed_points"], cq["mct_cases"]):
        assert pyc["label"] == cpc["label"], f"label mismatch {pyc['label']} vs {cpc['label']}"
        er = abs(float(pyc["r_Aq_over_As"]) - cpc["r"])
        ea = abs(float(pyc["As_over_Lam"]) - cpc["As_over_Lam"])
        max_mct_err = max(max_mct_err, er, ea)
    metrics["t3_mct_mp_vs_cpp_max_err"] = max_mct_err
    checks["t3_mct_matches_cpp_gl64"] = bool(max_mct_err < 1e-10)

    # 3. C++17 Q2..Q11 boost hierarchy matches exact rational Q3,Q5,Q7,Q9 from Python
    q11_by_d = {str(float(x["Delta"])): x for x in q11["deltas"]}
    max_q11_err = 0.0
    for i, n in enumerate((3, 5, 7, 9)):
        exact_v = t2["boost_hierarchy"]["exact_xxx_b2_Q3_to_Q9"][f"Q{n}"]["b2_float"]
        cpp_v = q11_by_d["1.0"]["b2_odd"][i]
        max_q11_err = max(max_q11_err, abs(exact_v - cpp_v))
    for D in ("0.5", "1.0", "1.5", "2.0"):
        for i in range(4):
            py_v = t2["boost_hierarchy"]["xxz_truncation_comparison"][D]["b2_per_charge"][i]
            cpp_v = q11_by_d[D]["b2_odd"][i]
            max_q11_err = max(max_q11_err, abs(py_v - cpp_v))
    metrics["t2_q11_vs_exact_max_err"] = max_q11_err
    checks["t2_q11_matches_python_exact"] = bool(max_q11_err < 1e-11)
    checks["t2_q11_xxx_positive_q11"] = bool(len(q11_by_d["1.0"]["b2_odd"]) >= 5 and q11_by_d["1.0"]["b2_odd"][4] > 0.0)

    # 4. C++17 SPDE conservation & physical ordering (critical > free diffusion, sound, gamma3)
    spde_by_name = {c["name"]: c for c in spde["cases"]}
    max_q_err_spde = max(max(c["max_Q_err"]) for c in spde["cases"])
    metrics["t3_spde_max_Q_err"] = max_q_err_spde
    metrics["t3_spde_betas"] = {k: v["beta_late_fit"] for k, v in spde_by_name.items()}
    checks["t3_spde_conserves_Q"] = bool(max_q_err_spde < 1e-9 and all(c["nan_samples"] == 0 for c in spde["cases"]))
    checks["t3_spde_critical_superdiffusive_vs_free"] = bool(
        spde_by_name["SU2_4mode_critical"]["D_s_eff"][-1] > spde_by_name["SU2_4mode_free_diffusion_lam0"]["D_s_eff"][-1]
        and spde_by_name["SU2_4mode_critical"]["beta_late_fit"] > spde_by_name["SU2_4mode_free_diffusion_lam0"]["beta_late_fit"]
    )
    checks["t3_spde_free_diffusive_near_0p5"] = bool(
        abs(spde_by_name["SU2_4mode_free_diffusion_lam0"]["beta_late_fit"] - 0.5) < 0.05
    )

    # 5. C++17 sparse Lindblad N=2,3 vs SymPy exact rational + continuity + #5068 bound check
    lnd_runs = {(r["model"], r["N"]): r for r in lnd["runs"]}
    err_n2 = abs(lnd_runs[("XXX", 2)]["D_eff"] - t4["lindblad_exact"]["Deff_N2_XXX_G1"])
    err_n3 = abs(lnd_runs[("XXX", 3)]["D_eff"] - t4["lindblad_exact"]["Deff_N3_XXX_G1"])
    max_lnd_res = max(r["rel_res"] for r in lnd["runs"])
    max_cont_err = max(abs(r["j_nn"] - r["j_end"]) for r in lnd["runs"] if r["model"] != "J1J2_0p25" and r["model"] != "J1J2_0p50")
    metrics["t4_lnd_vs_sympy_n2_n3_err"] = max(err_n2, err_n3)
    metrics["t4_lnd_max_solver_res"] = max_lnd_res
    metrics["t4_lnd_max_continuity_err"] = max_cont_err
    checks["t4_lnd_matches_sympy_n2_n3"] = bool(err_n2 < 1e-10 and err_n3 < 1e-10)
    checks["t4_lnd_solver_converged"] = bool(max_lnd_res < 1e-10)
    checks["t4_lnd_continuity_exact"] = bool(max_cont_err < 1e-10)
    # Check XXX D_eff(N) crosses above #5068's asymptotic curve ((1/G+2G)/9)*ln(N) by N=7!
    xxx_above_5068 = all(
        r["D_eff"] > r["bound_5068_asym"] for r in lnd["runs"] if r["model"] == "XXX" and r["N"] >= 7
    ) and lnd_runs[("XXX", 7)]["D_eff"] > lnd_runs[("XXX", 6)]["D_eff"]
    checks["t4_xxx_above_5068_asym_curve"] = bool(xxx_above_5068)

    # 6. C++17 classical SO(3) circuit conservation & YB integrable vs non-integrable check
    cl_by_name = {c["name"]: c for c in cl["chains"]}
    max_cl_q = max(c["max_Q_err"] for c in cl["chains"])
    max_cl_n = max(c["max_norm_err"] for c in cl["chains"])
    metrics["t5_classical_max_Q_err"] = max_cl_q
    metrics["t5_classical_max_norm_err"] = max_cl_n
    metrics["t5_classical_betas"] = {k: v["beta_late"] for k, v in cl_by_name.items()}
    checks["t5_classical_conserves_Q_and_norm"] = bool(max_cl_q < 1e-11 and max_cl_n < 1e-12)
    checks["t5_classical_all_betas_finite_physical"] = bool(
        all(math.isfinite(c["beta_late"]) and 0.3 < c["beta_late"] < 1.0 for c in cl["chains"])
    )

    # 7. Exact numeric sanity checks on key claims
    checks["t2_exact_b3_is_2_3"] = bool(t2["boost_hierarchy"]["exact_xxx_b2_Q3_to_Q9"]["Q3"]["b2_exact"] == "2/3")
    checks["t2_exact_b5_is_1_9"] = bool(t2["boost_hierarchy"]["exact_xxx_b2_Q3_to_Q9"]["Q5"]["b2_exact"] == "1/9")
    checks["t1_no_go_max_dim_neg_half"] = bool(t1["max_reversible_dim_pure_se_P_d1_z2"] == "-1/2")
    checks["t5_pdf_audit_count_22"] = bool(t5["primary_pdf_audit"]["verified_count"] == 22)

    all_ok = bool(all(checks.values()))
    return {"checks": checks, "metrics": metrics, "all_passed": all_ok}


def main():
    data_dir = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "data"
    res = run_checks(data_dir)
    out = ROOT / "results" / "cross_check_summary.json"
    if data_dir == ROOT / "data":
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(json.dumps(res, indent=2, sort_keys=True) + "\n")
    print(f"CROSS-CHECK all_passed = {res['all_passed']} ({sum(res['checks'].values())}/{len(res['checks'])})")
    for k, v in res["checks"].items():
        if not v:
            print(f"  FAIL: {k}")
    if not res["all_passed"]:
        sys.exit(1)


if __name__ == "__main__":
    main()
