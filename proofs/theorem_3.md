# Theorem 3 — $\mathrm{SO}(3)$-Covariant 4-Mode / 5-Mode Nonlinear Fluctuating Hydrodynamics and 1-Loop Mode-Coupling Theory

## Statement

Adding the $\mathrm{SU}(2)$-scalar $(P=-1, T=-1)$ torsion / energy-current density $q_3$ (and optionally energy $e$) to the three spin densities $\mathbf{s}$ gives the unique minimal $\mathrm{SO}(3)\times P\times T$-covariant fluctuating hydrodynamic system with marginal reversible couplings at $z = 3/2$:
$$\partial_t \mathbf{s} + \partial_x\!\left(\lambda_3 q_3 \mathbf{s} - D_s \partial_x \mathbf{s} + \sqrt{2 D_s \chi_s}\,\boldsymbol{\eta}_s\right) = 0,$$
$$\partial_t q_3 + \partial_x\!\left(\frac{\lambda_s}{2}|\mathbf{s}|^2 + \frac{\lambda_q}{2} q_3^2 + c_s e - D_q \partial_x q_3 + \sqrt{2 D_q \chi_q}\,\eta_q\right) = -\Gamma_3 q_3,$$
$$\partial_t e + \partial_x\!\left(c_s q_3 - D_e \partial_x e + \sqrt{2 D_e \chi_e}\,\eta_e\right) = 0.$$

1. **Exact detailed balance & discrete structure-preserving scheme.** Stationarity of the Gaussian invariant measure $Z^{-1}\exp\!\left[-\frac{1}{2}\int(|\mathbf{s}|^2/\chi_s + q_3^2/\chi_q + e^2/\chi_e)\,dx\right]$ holds **if and only if** $\lambda_s \chi_s = \lambda_3 \chi_q$ (and $\chi_e = \chi_q$ for symmetric $c_s$). On a periodic lattice, the finite-volume flux
   $$j^a_{j+1/2} = \frac{\lambda_3}{4}(q_j + q_{j+1})(s^a_j + s^a_{j+1}), \qquad j^q_{j+1/2} = \frac{\lambda_s}{4}(|\mathbf{s}_j|^2 + |\mathbf{s}_{j+1}|^2) + \frac{\lambda_q}{6}(q_j^2 + q_j q_{j+1} + q_{j+1}^2)$$
   conserves total $\mathbf{Q}$, $Q_3$, and $E$ identically, has zero global Liouville divergence, and preserves the exact discrete Gaussian Hamiltonian $H_G$ identically (verified symbolically in SymPy for $M = 5$ sites).

2. **Exact 1-loop self-consistent MCT fixed point for general $\mathrm{SO}(N_s)$ ($N_s = 3$ for $\mathrm{SU}(2)$).** Setting $\chi_s = \chi_q = 1$, $\Lambda = \lambda_3 = \lambda_s$, $\lambda_q = \alpha \Lambda$, and $\Gamma_3 = c_s = 0$, the 1-loop self-consistent scaling ansatz $C_a(k,t) = \exp(-A_a |k|^z t)$ fixes **$z = 3/2$ exactly** and yields the dimensionless fixed-point equation for $r = A_q / A_s$:
   $$r\, I_s(r) = \frac{N_s r + \alpha^2}{2 r}\, I_0, \qquad I_s(r) = \int_{-\infty}^{\infty}\frac{du}{2\pi}\frac{1}{|u|^{3/2} + r|1-u|^{3/2}}, \qquad I_0 = I_s(1).$$
   At $(N_s, \alpha) = (1, 1)$ (two decoupled Burgers modes $u_\pm = q_3 \pm s$), $r = 1$ identically; for $\mathrm{SU}(2)$ ($N_s = 3$), the three spin components broaden the scalar mode ($r > 1$, computed to 50 dps in `mpmath` and cross-checked with ISO C++17 GL64 quadrature).

3. **Exact crossover theorems for $c_s > 0$ and $\Gamma_3 > 0$.**
   - When integrability is broken ($\Gamma_3 > 0$, $\mathrm{SU}(2)$ preserved), 1-loop MCT gives a **finite** spin diffusivity shift $\delta D_s = \Lambda^2 / (2\sqrt{\Gamma_3(D_s + D_q)})$, restoring $z = 2$ on timescale $t_* \sim \Gamma_3^{-1} \propto \lambda^{-2}$. This directly explains why a single local torsion charge cannot account for the much slower $t_* \sim \lambda^{-6}$ crossover reported by Wang & Moore (`arXiv:2501.08866`) for $\mathrm{SU}(2)$-preserving perturbations of the full integrable chain.
   - When $q_3$ couples linearly to energy $e$ with nonzero sound speed $c_s > 0$ (as in the 5-mode truncation $(Q_2, Q_3)$ of XXX where $c_s = 1/\sqrt{2}$ and $b_3^2 = 2/3$), the 1-loop integral evaluates exactly to the $D_{\text{tot}}$-independent finite constant $\delta D_s = \Lambda^2 / (2 c_s)$ ($= \sqrt{2}/3$ for $(Q_2, Q_3)$ alone), restoring $z = 2$. Thus superdiffusion demands slow scalar modes accumulating at $v_\alpha \to 0$.

## Verification

- `scripts/prove_t3.py` (`data/results_t3.json`), `src/t1_ll_quad.cpp` (GL64 cross-check), and `src/t3_mct_spde.cpp` (`data/spde_t3.json`, conservative Strang-split OU+RK4 stochastic PDE benchmark on $N = 128$ periodic lattice).
- Note on relation to prior work: at $N_s = 1$, our equations recover the two-mode NLFH structure of De Nardis, Gopalakrishnan & Vasseur (`arXiv:2212.03696`, Eq. (8)); the generalization to the exact $\mathrm{SO}(3)$-covariant 4-mode/5-mode system, exact discrete invariant flux, general-$N_s$ MCT fixed-point ratios, and $c_s$-induced $\Lambda^2/(2c_s)$ cutoff are derived here.
