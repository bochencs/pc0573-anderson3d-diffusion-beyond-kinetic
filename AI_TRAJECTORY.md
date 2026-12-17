# Research and Verification Trajectory (`PC-573`)

- **Date (UTC):** 2026-12-17
- **Model:** GPT-6 series (xhigh)

## Workflow Summary

1. **Problem scoping and literature check.** Reviewed `PC-573` and primary literature on weak-coupling quantum diffusion in the 3D discrete Anderson model, including Erdős–Salmhofer–Yau (arXiv:math-ph/0502025, arXiv:math-ph/0512014, arXiv:math-ph/0512015), Hernández (arXiv:2206.12998), Black–Drogin–Hernández (arXiv:2506.06468v2), and Fu (arXiv:2611.00598v1).
2. **Proof construction.** Derived a single-height-jump one-resolvent control up to $Q = \lambda^{-b}$ ($b < 1/2$) with a self-contained $Q = 1$ initialization from BDH Proposition 3.1, closed the odd-current two-resolvent trace equation in its own norm up to $b < 3/8$ using inversion-parity cancellation and separate Gaussian Poincaré bounds, and converted the resulting resolvent second-moment limit into an instantaneous MSD limit for both $g(H)\delta_0$ and $g(A)\delta_0$ via subadditivity and Laplace-transform uniqueness without monotonicity.
3. **Independent verification.** Audited all hypotheses and conclusions imported from BDH (arXiv:2506.06468v2), confirmed all exponent margins, verified exact ESY diffusion-coefficient normalization, and checked all algebraic, Ward, Gaussian moment, and exponent identities via `verify_pc0573.py`.
