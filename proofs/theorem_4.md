# Theorem 4 — $\mathrm{SO}(3)$-Covariant Boundary-Driven Lindblad NESS and Exact Spin-Current Moments

## Statement

1. **Exact $\mathrm{SO}(3)$-covariant Lindblad linearity.** For $H = \sum_{j=1}^{N-1} \mathbf{S}_j \cdot \mathbf{S}_{j+1}$ with independent isotropic end resets of rate $\Gamma > 0$ to $\rho_\pm = \frac{1}{2}(I \pm \mu\,\hat{\mathbf{n}}\cdot\mathbf{S})$ along an arbitrary unit vector $\hat{\mathbf{n}} \in S^2$, the linear-response steady spin current satisfies $\langle \mathbf{j}_j \rangle / \mu = j_N(\Gamma)\,\hat{\mathbf{n}}$ identically, independent of $\hat{\mathbf{n}}$. Verified symbolically over the full 15-element Pauli basis for $N = 2$ with arbitrary $(n_x, n_y, n_z)$.

2. **Exact closed-form rational $D_{\mathrm{eff}}(N) = 2(N-1)j_N$ at $N = 2, 3$.** Using SymPy over the exact reachable Pauli-Krylov subspace, we obtain closed-form rational functions of $(\Gamma, \Delta, J_2)$ for XXX, XXZ, and $J_1$–$J_2$ chains (showing in particular that $D_{\mathrm{eff}}(N=2)$ is strictly independent of $\Delta$, while $N=3$ separates XXX, XXZ, and $J_1$–$J_2$). Exact continuity $j_{\text{nn}} = j_{\text{end}}$ is verified identically.

3. **Sparse ISO C++17 Lindblad NESS comparison and `#5068` asymptotic curve check.** Solving the linear-response Liouvillian in the exact reachable Pauli subspace via left-Jacobi-preconditioned restarted GMRES(40) (`src/t4_lindblad_ed.cpp`) reproduces the exact SymPy rational values at $N = 2, 3$ to $3.33\times 10^{-16}$ (all 26 solves converge to residual $\le 7.04\times 10^{-13}$), confirms current continuity $j_{\text{nn}} = j_{\text{end}}$ for nearest-neighbor models ($\le 1.96\times 10^{-14}$), and compares XXX ($N = 2, \dots, 7$) against $\mathrm{SU}(2)$-symmetric non-integrable $J_1$–$J_2$ ($J_2 = 0.25, 0.50$, $N = 2, \dots, 6$) and $\mathrm{SU}(2)$-breaking XXZ ($\Delta = 0.50, 1.50$, $N = 2, \dots, 6$). Compared against the **asymptotic** ($\liminf_{N\to\infty}$) lower-bound curve $\frac{\Gamma^{-1}+2\Gamma}{9}\ln N = \frac{1}{3}\ln N$ at $\Gamma = 1$ from accepted submission `#5068` (Kuang & Yu, Dec 2026), `data/lindblad_t4.json` shows **$N = 2$ through $N = 6$ lie strictly below** the asymptotic curve and **only $N = 7$ lies strictly above** (consistent with `#5068`'s bound holding asymptotically as $N\to\infty$):

   | $N$ | $D_{\mathrm{eff}}(N)$ (XXX, $\Gamma = 1$) | $\frac{1}{3}\ln N$ (`#5068` asymptotic curve) | Above curve? |
   |---:|---:|---:|:---:|
   | 2 | `0.166667` | `0.231049` | No |
   | 3 | `0.310345` | `0.366204` | No |
   | 4 | `0.413588` | `0.462098` | No |
   | 5 | `0.499806` | `0.536479` | No |
   | 6 | `0.578296` | `0.597253` | No |
   | 7 | `0.651118` | `0.648637` | **Yes** |

4. **Exact thermodynamic spin-current autocorrelation moments and Krylov coefficients.** Via exact symbolic Pauli-string algebra in the infinite-chain limit, we compute exact polynomial formulas for $m_0, m_2, m_4$ in $(\Delta, J_2)$, plus $m_6$ and Lanczos/Krylov coefficients $(b_1^2, b_2^2, b_3^2)$ for XXX and XXZ, verifying exact Hankel identities $b_1^2 = m_2/m_0$ and $b_2^2 = (m_0 m_4 - m_2^2)/(m_0 m_2)$.

## Verification

- `scripts/prove_t4.py` (`data/results_t4.json`, `11/11`) and `src/t4_lindblad_ed.cpp` (`data/lindblad_t4.json`).
- Note on scope: finite-$N$ exact NESS solves up to $N = 7$ probe the pre-asymptotic regime and do not prove $D_{\mathrm{eff}}(N) \propto N^{1/2}$ asymptotically; they provide falsifiable benchmarks and illustrate crossing above `#5068`'s asymptotic curve at $N = 7$ without repeating `#5068`'s auxiliary-charge proof.
