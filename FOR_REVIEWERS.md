# Guide for Reviewers (10-Minute Audit)

This repository cleanly separates **proved unconditional structural theorems** (Ward 1) from the **unweighted unforced periodic regularity frontier** (Ward 2), enforced automatically by `tools/sop_gate.py --latex` (`LTX-0`).

## Ward 1 — Unconditional Results (Check in 5 Minutes)
1. **Pure-`Init` Lean 4 Kernel (`12` build jobs, `< 3s`, zero Mathlib, zero `sorry`, `warningAsError = true`):**
   - Run `(cd lean && lake build && lake exe check)`.
   - Inspect [`lean/NavierStokesKernel/HelicalInvolution.lean`](lean/NavierStokesKernel/HelicalInvolution.lean): verifies `lamb_helical_factorization`, `helicity_flux_vanishes`, `waleffe_homochiral_plus_zero`, `waleffe_homochiral_minus_zero`, `waleffe_heterochiral_ppm`, `waleffe_heterochiral_mmp`, `waleffe_heterochiral_triangle_bound`, `chiral_surplus_conservation`, `one_half_closure_bound`, `parity_helicity_anticommute`, and `parity_symmetric_zero_helicity`.
2. **Exact Arithmetic + Arb Ball Enclosure + 3D Galerkin Conservation (`explore/verification/verify_helical_involution.py`):**
   - `NS1`: exact integer Lamb-helical identity + wrong-sign failing twin.
   - `NS2`: exact `(3, 4, 5)` Pythagorean Waleffe symbol (`0` homochiral, `±6, ±10, ±16` heterochiral) + unsigned averaged failing twin (`94 != 0`).
   - `NS3`: `python-flint` Arb enclosure on the thickened 6-mode frequency cubes (`d = 1/100`), proving paired critical flux strictly `> 6` while energy flux encloses `0`.
   - `NS4`: live aliasing-free 3D Galerkin RK4 evolution proving chiral-surplus defect `< 1e-6` on true 3D NS vs. `> 0.1` on an explicit energy-preserving, helicity-breaking averaged failing twin.

## Ward 2 — Three Hard Referee Questions

1. **Does this paper claim to solve the Clay Navier–Stokes Millennium problem?**
   **No.** `open:ns_endpoint` is explicitly typed `open` in `THEOREM_DAG.json` and in `NavierStokes_Residual.tex`. Any attempt to declare it proved fails `tools/sop_gate.py --latex` (`LTX-0`).
2. **How does this bypass Tao's (2016) averaged Navier–Stokes blowup barrier?**
   Tao's averaged bilinear operator preserves kinetic energy $\langle u, \tilde{B}(u,u)\rangle = 0$ and scaling, but breaks exact helicity conservation $\langle \operatorname{curl} u, \tilde{B}(u,u)\rangle = 0$ and the Lamb-vector helical factorization `Theorem 1`. Our `Theorem 2` (chiral-surplus conservation) and `Theorem 3` (one-half dissipation closure) hold strictly for true 3D Navier–Stokes and fail explicitly on the energy-preserving helicity-breaking failing twin in `NS4`.
3. **Why does `Theorem 3` not immediately close all smooth initial data?**
   On parity-symmetric ($P_{\mathrm{par}}u = u$) trajectories, `Proposition 4` forces $A_+ \equiv A_-$ and $D_+ \equiv D_-$, so $\min(D_+, D_-) = \frac{1}{2} D$, which has critical scaling $\lambda^0$ while Leray's kinetic energy $\int_0^T \|\nabla u\|_2^2\,dt \le E_0/\nu$ is supercritical ($\lambda^{-1}$). Parity-fixed flow implies zero helicity, not conversely. The early interval for arbitrary data remains open.

## New: review the actual trajectory settlement

Read [the finite certificate](docs/analysis/trajectory_return.md), then run:

```sh
python3 -OB explore/verification/verify_trajectory_return.py
python3 -OB explore/verification/verify_high_high_signed_return.py
```

Check the full residual beyond the reference cutoff, the skew-commutator estimate, the interface Schur enclosure, and the first nonlinear heat return. The explicit three-dimensional interacting family has a strict rational global error margin; the general certificate is complete on the regular branch, not guaranteed on every datum. These are analytic proofs with finite arithmetic replay, not new Lean analytic theorems. A failed certificate is not a blowup finding.

The same verifier now also replays the exact signed commutator on nonzero triad flux, nonzero cross-packet forcing, and all 100 sample packet-count budgets (32,997 total exact checks). In the [full nonlinear return](docs/analysis/trajectory_return.md#full-nonlinear-return-arbitrarily-many-separated-packets-at-amplitude-proportional-to-frequency), isolate each exact Galerkin packet, check the sum of *all* cross interactions, and derive the uniform critical estimate directly. The continuum proof works for arbitrary finite packet counts, not just the enumerated counts; insufficient separation fails only the sufficient test.

## Three new independent proof checks

- [Arbitrary-amplitude planar scenes](docs/analysis/trajectory_return.md#arbitrary-amplitude-nonlinear-scenes-in-different-planes): test rank-two Fourier embeddings, planar vorticity cancellation, parabolic scaling and all ordered cross-return budgets.
- [Every datum's regular carrier](docs/analysis/trajectory_return.md#every-datum-has-a-lossless-regular-carrier): check the swap on occupied as well as empty destinations, conjugacy failure already for the heat generator, and the exact cross heat integrals.
- [Original-data changing coordinate](docs/analysis/trajectory_return.md#6-an-all-data-signed-trajectory-bound-on-the-original-scene): test the weighted enstrophy derivative, the chiral product rule and total-variation estimate, and the scalar failing twin for stripping denominators. The failing twin is not a Navier–Stokes solution.

The finite verifier replays exact algebra and sufficient margins, not a continuum theorem. Read [the scope of the unforced question](OPEN_STATEMENTS.md) for the distinction from the 2026 forced-breakdown announcement.
