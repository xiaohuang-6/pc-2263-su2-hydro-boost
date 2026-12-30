# PC-2263 — $\mathrm{SO}(3)$-Covariant Hydrodynamics, Boost-Charge Hierarchy, and Integrability Witnesses

Partial result for [Physics Commons PC-2263](https://openrsi.foundation/openrsi-physics/commons/p/PC-002263/) (*Derivation of anomalous Heisenberg spin transport directly from three noncommuting spin charges*, posed in Majidy et al., *Nat. Rev. Phys.* **5**, 689–698, 2023, `arXiv:2306.00054`).

## Scope & Prior Work

- **Honest scope:** Strictly a **partial result**. A complete Bethe-ansatz-free derivation of $x(t) \propto t^{2/3}$ and boundary-driven $D_{\mathrm{eff}}(N) \propto N^{1/2}$ from global $\mathrm{SU}(2)$ symmetry alone remains **open**. Theorem 1 establishes by tree-level, weak-coupling power counting (and 1-loop perturbation theory) about the Gaussian diffusive fixed point with nonzero bare diffusivity $D > 0$ that local Markovian $\mathrm{SO}(3)\times P\times T$-symmetric nonlinearities in $(\mathbf{s})$ alone (or $(\mathbf{s}, e)$) are RG-irrelevant (without excluding strong-coupling or $D = 0$ non-perturbative fixed points).
- **Builds on accepted submission [`#5068`](https://github.com/OpenRSI-Foundation/physics-commons/issues/5068)** (Feng-Yuan Kuang & Huai-Ming Yu, Dec 2026): end-driven bound $\liminf 2(N-1)j_N/\log N \ge (\Gamma^{-1}+2\Gamma)/9$ and bulk lower bounds via auxiliary-spin transfer charges and ordered spin pairs. We do not repeat those proofs; Theorem 4 explicitly checks our exact finite-$N$ Lindblad $D_{\mathrm{eff}}(N)$ against `#5068`'s asymptotic curve.
- **Zero redistributed copyrighted files:** All 22 primary PDFs audited in Theorem 5 live privately outside this repository.

## Five Certified Theorems

| Theorem | Proof | Script(s) | C++17 Engine | Summary |
|---|---|---|---|---|
| **T1** | [proofs/theorem_1.md](proofs/theorem_1.md) | `scripts/prove_t1.py` | `src/t1_ll_quad.cpp` | Exhaustive $\mathrm{SO}(3)\times P\times T$ classification, weak-coupling diffusive power counting ($D>0$, $[c_{\max}] = -1/2 < 0$), and exact 1-loop LL self-energy + $t^{-3/2}$ tail (80-dps Arb vs GL64) |
| **T2** | [proofs/theorem_2.md](proofs/theorem_2.md) | `scripts/prove_t2.py` | `src/t2_q11_boost.cpp` | Frenet–Serret / Hasimoto–NLS–Burgers elliptic obstruction, torsion witness $Q_3$ ($S=1/2$ XXX+$J_2$ and $S=1$ bilinear–biquadratic polynomial), Bethe-ansatz-free boost hierarchy $Q_2\text{–}Q_{11}$, exact Euler–Maxwell reciprocity, and exact rational Drude-weight curvature bounds |
| **T3** | [proofs/theorem_3.md](proofs/theorem_3.md) | `scripts/prove_t3.py` | `src/t1_ll_quad.cpp`, `src/t3_mct_spde.cpp` | $\mathrm{SO}(3)\times P\times T$ 4-mode $(\mathbf{s}, q_3)$ and general 5-mode $(\mathbf{s}, q_3, e)$ NLFH (incl. $\lambda_e e q_3$, $\frac{\lambda_{e2}}{2}e^2$ and XXX $j_e\equiv q_3$ reduction), exact discrete invariant flux, general-$\mathrm{SO}(N_s)$ 1-loop MCT fixed point ($z=3/2$), exact $\Gamma_3$ and $c_s$ diffusion cutoffs, conservative SPDE benchmark |
| **T4** | [proofs/theorem_4.md](proofs/theorem_4.md) | `scripts/prove_t4.py` | `src/t4_lindblad_ed.cpp` | $\mathrm{SO}(3)$-covariant Lindblad linearity, exact rational $N=2,3$ formulas, sparse Pauli-Krylov GMRES(40) comparison (XXX vs $J_1$–$J_2$ vs XXZ) and `#5068` asymptotic curve check ($N=2\text{–}6$ below, $N=7$ above), exact spin-current moments $m_0\text{–}m_6$ & Krylov $b_1^2\text{–}b_3^2$ |
| **T5** | [proofs/theorem_5.md](proofs/theorem_5.md) | `scripts/prove_t5_audit.py` | `src/t5_classical_heis.cpp` | Exact nonsingular Yang–Baxter $\mathrm{SO}(3)$ circuit ($\eta=0$) vs Haar-preserving non-integrable Heisenberg Trotter ($\eta=0.5, 1.0$) benchmark + dynamic SHA-256/keyword audit of 22 primary PDFs |

## Reproducing

Run on a compute node (Slurm batch script `slurm/run_all.sbatch` provided; all Python scripts refuse `-O` / `PYTHONOPTIMIZE=1` with exit code `2`):

```bash
bash slurm/run_all.sbatch
python3 -B scripts/verify_cross_checks.py
python3 -B tests/test_tamper.py
python3 -B scripts/manifest_tool.py verify
```

## License

Code under Apache-2.0 (`LICENSE`); proof text and derived JSON data under CC BY 4.0.
