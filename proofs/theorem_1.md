# Theorem 1 — $\mathrm{SO}(3)\times P\times T$ Invariant Classification, Pure-Charge RG No-Go, and 1-Loop Landau–Lifshitz Memory Kernel

## Statement

Consider a one-dimensional lattice or continuum system with conserved $\mathfrak{su}(2)$ spin density $\mathbf{s}(x,t) = (s^1, s^2, s^3)$ obeying $\partial_t s^a + \partial_x j^a = 0$, global $\mathrm{SO}(3)$ covariance, spatial reflection $P$ ($x \mapsto -x$, $\mathbf{s} \mapsto +\mathbf{s}$), time reversal $T$ ($t \mapsto -t$, $\mathbf{s} \mapsto -\mathbf{s}$), and delta-correlated Gaussian equilibrium fluctuations $\langle s^a(x) s^b(0) \rangle = \chi \delta^{ab} \delta(x)$ (scaling dimension $\Delta_s = d/2$). Optionally include a conserved $\mathrm{SO}(3)$-scalar energy density $e$ ($P = +1$, $T = +1$, $\Delta_e = d/2$).

1. **Exact tree-level RG scaling dimension.** Any $\mathrm{SO}(3)$-covariant local current monomial in $j^a$ of polynomial degree $p \ge 1$ in the densities and spatial derivative order $m \ge 0$ has coupling scaling dimension
   $$[c_{p,m}] = z - 1 - m - \frac{p-1}{2}\, d.$$
2. **Pure-charge $\mathrm{SO}(3)\times P$ RG No-Go Theorem.** At $d = 1$ and the Gaussian diffusive fixed point $z = 2$, reversible terms in $j^a$ require $(P, T) = (-1, +1)$. For pure $(\mathbf{s})$ or $(\mathbf{s}, e)$ local Markovian closures:
   - $P = (-1)^m = -1$ forces $m$ odd ($m \ge 1$).
   - $[c_{p,m}] = \frac{3-p}{2} - m \le 0$ for all $p \ge 1, m \ge 1$, with equality solely at $(p,m) = (1,1)$ ($\partial_x s^a$), which has $T = -1$ (dissipative linear diffusion).
   - At $m = 0$, $s^a$ and $(\mathbf{s}\cdot\mathbf{s})s^a$ and $e s^a$ are all $P$-even and hence forbidden in $j^a$; the unique $\mathrm{SO}(3)$ quadratic vector $\varepsilon_{abc} s^b s^c \equiv 0$ vanishes identically.
   - Hence the maximal RG dimension of **any** reversible $\mathrm{SO}(3)\times P\times T$-allowed nonlinearity in $j^a$ is $[g_0] = -1/2 < 0$, realized uniquely by the Landau–Lifshitz current $g_0 \varepsilon_{abc} s^b \partial_x s^c$.
   - Likewise in the scalar energy current $j_e$ (requiring reversible $(J, P, T) = (0, -1, -1)$), odd $T$ requires odd $n_s$; $n_s = 1$ cannot contract to an $\mathrm{SO}(3)$ scalar, and the minimal $n_s = 3$ invariant $\mathbf{s}\cdot(\mathbf{s}\times\partial_x \mathbf{s}) \equiv 0$, forcing $m \ge 3$ ($\mathbf{s}\cdot(\partial_x\mathbf{s}\times\partial_x^2\mathbf{s})$, $[c] = -3$).
   - Consequently, global $\mathrm{SU}(2)$ conservation plus $P$-symmetry plus a finite-charge local Markovian closure in $(\mathbf{s})$ or $(\mathbf{s}, e)$ **always flows to ordinary diffusion ($z = 2$)**.
3. **Minimal symmetry-allowed relevant coupling.** Introducing a conserved $\mathrm{SO}(3)$-scalar density $q_3$ with $(P, T) = (-1, -1)$ and $\Delta_{q_3} = d/2$ (realized microscopically on the XXX chain by the discrete torsion / energy current $Q_3 = \sum_j \mathbf{S}_{j-1}\cdot(\mathbf{S}_j \times \mathbf{S}_{j+1})$) enables $j^a \supset \lambda_3 q_3 s^a$ with $(J, P, T) = (1, -1, +1)$ and scaling dimension $[\lambda_3] = z - 3/2$: **relevant** ($+1/2$) at $z = 2$ and **marginal** ($0$) at $z = 3/2$.
4. **Exact 1-loop MSRJD self-energy of stochastic Landau–Lifshitz–diffusion.** For $\partial_t s^a = D\partial_x^2 s^a + g_0 \partial_x(\varepsilon_{abc} s^b \partial_x s^c) + \partial_x \xi^a$ with $\langle \xi^a \xi^b \rangle = 2\chi D \delta^{ab}\delta(x)\delta(t)$, the Gaussian measure is exactly stationary ($\mathbf{s}\cdot(\mathbf{s}\times\partial_x^2\mathbf{s}) \equiv 0$). With symmetric Fourier vertex $V_{abc}(k; q, k-q) = -g_0 k(k-2q)\varepsilon_{abc}$, shifting $q = k/2 + u$, $p = k/2 - u$, and summing $\sum_{b,c}\varepsilon_{abc}\varepsilon_{cbd} = -2\delta_{ad}$ yields the exact 1-loop diffusion shift (with UV cutoff $\Lambda$):
   $$\delta D^{(1)}(k,\omega) = \frac{\Sigma^{(1)}(k,\omega)}{k^2} = 4\chi g_0^2 \int_{-\Lambda}^{\Lambda}\frac{du}{2\pi}\frac{u^2}{-i\omega + \frac{D}{2}k^2 + 2Du^2} = \frac{2\chi g_0^2 \Lambda}{\pi D} - \frac{\chi g_0^2}{D\sqrt{2D}}\sqrt{-i\omega + \frac{D}{2}k^2} + \mathcal{O}(\Lambda^{-1}).$$
   At $k = 0$, $\operatorname{Re}\delta D^{(1)}(0,\omega) = \delta D_0 - \frac{\chi g_0^2}{2 D^{3/2}}\sqrt{|\omega|}$, giving a finite enhanced diffusion constant and the integrable $t^{-3/2}$ long-time tail rather than $\omega^{-1/3}$ superdiffusion.

## Verification

- Symbolic checks: `scripts/prove_t1.py` (`data/results_t1.json`).
- 80-dps `python-flint` Arb enclosure cross-checked against 80-dps `mpmath.quad` and independent zero-warning ISO C++17 64-point composite Gauss–Legendre quadrature (`src/t1_ll_quad.cpp`).
- Relation to prior work: consistent with the non-Abelian EFT irrelevance result of Glorioso et al. (`arXiv:2007.13753`, pp. 11–13), extending it with an explicit exhaustive $(p,m)$ classification, $(P,T)$ parity table including $q_3$, and the exact closed-form 1-loop finite-cutoff self-energy and long-time-tail coefficient.
