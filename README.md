# Instantaneous Mean-Square Displacement Beyond Kinetic Time in the 3D Gaussian Anderson Model (`PC-573`)

## Summary

This repository contains a self-contained mathematical proof and exact symbolic verification script addressing `PC-573` (*Linear mean-square displacement at fixed weak disorder in the 3D Anderson model*) in the weak-coupling regime beyond kinetic time.

Consider the discrete three-dimensional Anderson Hamiltonian $H = A + \lambda V$ on $\ell^2(\mathbb{Z}^3)$ with nearest-neighbor adjacency $A$ (dispersion $h(k) = 2\sum_{j=1}^3 \cos k_j$) and i.i.d. standard real Gaussian site potentials $V_x \sim \mathcal{N}(0,1)$ (conjugating by $(-1)^{\sum x_j}$ and shifting by $6$ converts to $-\Delta + \lambda V$). Let $K \subset (-6, 6) \setminus \{-2, 0, 2\}$ be compact, let $\rho(E)$ and $\rho_j(E)$ denote the pushforward densities of Haar measure and $|\partial_j h|^2$ under $h$, and let $g \in C_c^\infty(K)$ be nonzero real.

- **Instantaneous diffusive MSD beyond kinetic time up to $\kappa < 3/8$:** For every fixed $0 < \kappa < 3/8$, $T = \lambda^{-2-\kappa}$, and $s > 0$,
  $$\lim_{\lambda \downarrow 0} \frac{\lambda^2}{T} \, \mathbb{E} \|X_j e^{-i s T H} \psi\|^2 = s C_j, \qquad C_j = \frac{1}{\pi} \int g(E)^2 \frac{\rho_j(E)}{\rho(E)}\,dE,$$
  for both the random energy-filtered packet $\psi = g(H)\delta_0$ and the deterministic packet $\psi = g(A)\delta_0$, matching the exact Erdős–Salmhofer–Yau bulk diffusion coefficient.
- **Method:** Using only the kinetic-scale mapping and finite-volume transfer estimates of Black–Drogin–Hernández (arXiv:2506.06468v2, Propositions 2.1 and 3.1), we control the single-resolvent self-consistent equation up to $b < 1/2$ by a single height jump, close the odd-current two-resolvent equation in its own $L^2$-trace norm up to $b < 3/8$ via parity cancellation and separate Gaussian Poincaré bounds (without importing any two-resolvent local law below the kinetic scale), and invert the damped Plancherel–Laplace transform to an **instantaneous** MSD limit without assuming monotonicity via subadditivity of $F(t) = \|(\partial U_t) g(H)\|_\tau$.

## Scope and Honest Limitations

- This is a partial result on `PC-573`; the original conjecture asks for uniform $[-1,1]$ site disorder, the unfiltered point source $\delta_0$, and fixed small $\lambda > 0$ for all sufficiently large times $t \to \infty$.
- The present proof uses i.i.d. real Gaussian disorder, smooth bulk energy-localized packets avoiding the band edges and critical energies $\{-2, 0, 2\}$, and the joint scaling limit $T = \lambda^{-2-\kappa}$ ($0 < \kappa < 3/8$) as $\lambda \downarrow 0$. The explicit algebraic obstruction in the current closure is $a\sqrt{Q} = \lambda^{3/4} Q^2 = O(1)$ at $Q = \lambda^{-3/8}$.

## Files

- `PROOF.md`: Complete mathematical proof (Sections 1–3).
- `verify_pc0573.py`: Standalone SymPy verification script checking Gaussian integration-by-parts identities through degree 4, exact nonuniform resolvent/Ward/commutator/same-sign trace identities, exponent bookkeeping and threshold ceilings ($1/2$ scalar, $3/8$ current), and Laplace-inversion diffusion coefficient normalization.
- `AI_TRAJECTORY.md`: Concise research workflow and verification summary.
- `LICENSE`: Apache-2.0 license.
- `SHA256SUMS.txt`: SHA-256 checksums of repository files.

## Reproduction

```bash
python3 verify_pc0573.py
shasum -a 256 -c SHA256SUMS.txt
```
