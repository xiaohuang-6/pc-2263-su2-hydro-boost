#!/usr/bin/env python3
"""Adversarial 34-test tamper suite verifying every gate, theorem JSON, cross-check, and manifest."""
import json
import os
import pathlib
import shutil
import subprocess
import sys
import tempfile

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "scripts"))
from _guard import refuse_optimize

refuse_optimize()

ROOT = pathlib.Path(__file__).resolve().parents[1]
VERIFY = ROOT / "scripts" / "verify_cross_checks.py"
MANIFEST = ROOT / "scripts" / "manifest_tool.py"
VALIDATE = ROOT / "scripts" / "validate_issue.py"


def run_cmd(cmd, env=None):
    return subprocess.run(cmd, env=env, capture_output=True, text=True)


def copy_data(dst: pathlib.Path):
    shutil.copytree(ROOT / "data", dst / "data")


def tamper_data(name, mutator):
    with tempfile.TemporaryDirectory() as td:
        p = pathlib.Path(td)
        copy_data(p)
        fp = p / "data" / name
        obj = json.loads(fp.read_text())
        mutator(obj)
        fp.write_text(json.dumps(obj))
        r = run_cmd([sys.executable, "-B", str(VERIFY), str(p / "data")])
        return r.returncode != 0


def run_suite():
    tests = []

    def add(label, fn):
        ok = bool(fn())
        tests.append((label, ok))
        print(f"  [{'PASS' if ok else 'FAIL'}] {label}")

    # 1. Baseline clean cross-check passes
    add("baseline_cross_check_passes", lambda: run_cmd([sys.executable, "-B", str(VERIFY)]).returncode == 0)

    # 2-5. -O and PYTHONOPTIMIZE=1 refused with literal exit 2 across scripts
    for s in ("prove_t1.py", "prove_t2.py", "verify_cross_checks.py"):
        add(f"refuse_dash_O_{s}", lambda s=s: run_cmd([sys.executable, "-O", "-B", str(ROOT / "scripts" / s)]).returncode == 2)
    env_opt = dict(os.environ)
    env_opt["PYTHONOPTIMIZE"] = "1"
    add("refuse_PYTHONOPTIMIZE_1", lambda: run_cmd([sys.executable, "-B", str(VERIFY)], env=env_opt).returncode == 2)

    # 6-10. Flip checked_by_calculation in each theorem JSON
    for i in range(1, 6):
        add(f"tamper_t{i}_checked_false", lambda i=i: tamper_data(f"results_t{i}.json", lambda o: o.__setitem__("checked_by_calculation", False)))

    # 11-15. Flip an inner check boolean in each theorem JSON
    for i in range(1, 6):
        def mut_inner(o):
            k = next(iter(o["checks"]))
            o["checks"][k] = False
        add(f"tamper_t{i}_inner_check", lambda i=i, m=mut_inner: tamper_data(f"results_t{i}.json", m))

    # 16. T1 Arb vs C++17 drift
    add("tamper_t1_arb_drift", lambda: tamper_data("results_t1.json", lambda o: o["arb_benchmarks"][0].__setitem__("delta_D_re", "9.999")))

    # 17. T1 no-go max dim tampered
    add("tamper_t1_nogo_dim", lambda: tamper_data("results_t1.json", lambda o: o.__setitem__("max_reversible_dim_pure_se_P_d1_z2", "0")))

    # 18. T2 exact b3^2 fraction tampered
    add("tamper_t2_b3_fraction", lambda: tamper_data("results_t2.json", lambda o: o["boost_hierarchy"]["exact_xxx_b2_Q3_to_Q9"]["Q3"].__setitem__("b2_exact", "1/2")))

    # 19. T2 exact b5^2 fraction tampered
    add("tamper_t2_b5_fraction", lambda: tamper_data("results_t2.json", lambda o: o["boost_hierarchy"]["exact_xxx_b2_Q3_to_Q9"]["Q5"].__setitem__("b2_exact", "1/4")))

    # 20. T2 C++ Q11 mismatch
    add("tamper_t2_q11_cpp_mismatch", lambda: tamper_data("q11_boost.json", lambda o: o["deltas"][1]["b2_odd"].__setitem__(0, 0.55)))

    # 21. T2 Q11 truncated length
    add("tamper_t2_q11_truncated", lambda: tamper_data("q11_boost.json", lambda o: o["deltas"][1]["b2_odd"].pop()))

    # 22. T3 I0 mismatch vs C++ GL64
    add("tamper_t3_I0_mismatch", lambda: tamper_data("cpp_quad_t1_t3.json", lambda o: o.__setitem__("mct_I0", o["mct_I0"] + 0.01)))

    # 23. T3 MCT fixed-point ratio r mismatch
    add("tamper_t3_mct_r_mismatch", lambda: tamper_data("cpp_quad_t1_t3.json", lambda o: o["mct_cases"][2].__setitem__("r", 9.9)))

    # 24. T3 SPDE charge non-conservation
    add("tamper_t3_spde_Q_drift", lambda: tamper_data("spde_t3.json", lambda o: o["cases"][0]["max_Q_err"].__setitem__(0, 1e-2)))

    # 25. T3 SPDE free diffusion beta corrupted
    add("tamper_t3_spde_free_beta", lambda: tamper_data("spde_t3.json", lambda o: o["cases"][3].__setitem__("beta_late_fit", 0.9)))

    # 26. T4 Lindblad N=2 mismatch vs SymPy
    add("tamper_t4_lnd_n2_mismatch", lambda: tamper_data("lindblad_t4.json", lambda o: o["runs"][0].__setitem__("D_eff", 9.9)))

    # 27. T4 Lindblad solver residual blown up
    add("tamper_t4_lnd_residual", lambda: tamper_data("lindblad_t4.json", lambda o: o["runs"][0].__setitem__("rel_res", 1e-2)))

    # 28. T4 XXX N=7 violates #5068 asymptotic curve
    add("tamper_t4_violates_5068", lambda: tamper_data("lindblad_t4.json", lambda o: o["runs"][5].__setitem__("D_eff", 0.001)))

    # 29. T4 continuity broken
    add("tamper_t4_continuity_broken", lambda: tamper_data("lindblad_t4.json", lambda o: o["runs"][1].__setitem__("j_nn", 9.9)))

    # 30. T5 classical Q conservation broken
    add("tamper_t5_classical_Q_drift", lambda: tamper_data("classical_t5.json", lambda o: o["chains"][0].__setitem__("max_Q_err", 1e-3)))

    # 31. T5 classical unit-norm broken
    add("tamper_t5_classical_norm_drift", lambda: tamper_data("classical_t5.json", lambda o: o["chains"][1].__setitem__("max_norm_err", 1e-3)))

    # 32. T5 PDF audit count lowered
    add("tamper_t5_pdf_count", lambda: tamper_data("results_t5.json", lambda o: o["primary_pdf_audit"].__setitem__("verified_count", 21)))

    # 33. Manifest rejects modified file
    def tamper_manifest_mod():
        with tempfile.TemporaryDirectory() as td:
            dst = pathlib.Path(td) / "repo"
            shutil.copytree(ROOT, dst, ignore=shutil.ignore_patterns(".git", "bin", "*.pyc"))
            target = dst / "data" / "results_t1.json"
            target.write_text(target.read_text() + " ")
            return run_cmd([sys.executable, "-B", str(MANIFEST), "verify", str(dst)]).returncode != 0
    add("tamper_manifest_modified_file", tamper_manifest_mod)

    # 34. Manifest rejects unexpected extra file
    def tamper_manifest_extra():
        with tempfile.TemporaryDirectory() as td:
            dst = pathlib.Path(td) / "repo"
            shutil.copytree(ROOT, dst, ignore=shutil.ignore_patterns(".git", "bin", "*.pyc"))
            (dst / "ROGUE_FILE.txt").write_text("tamper\n")
            return run_cmd([sys.executable, "-B", str(MANIFEST), "verify", str(dst)]).returncode != 0
    add("tamper_manifest_extra_file", tamper_manifest_extra)

    passed = sum(1 for _, ok in tests if ok)
    total = len(tests)
    print(f"TAMPER SUITE: {passed}/{total} passed")
    out = ROOT / "results" / "tamper_summary.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps({"passed": passed, "total": total, "tests": [{"name": n, "ok": ok} for n, ok in tests]}, indent=2) + "\n")
    if passed != total:
        sys.exit(1)


if __name__ == "__main__":
    run_suite()
