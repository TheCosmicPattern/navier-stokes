# Guide for reviewers

The manuscript proves criteria for arbitrary data. The estimate needed to apply them on every finite horizon remains open. The tools check finite examples, selected algebra and agreement of the recorded question.

## Evidence by method
1. **Pure-`Init` Lean 4 Kernel (`12` build jobs, `Init`, zero Mathlib, zero `sorry`, `warningAsError = true`):**
   - Run `(cd lean && lake build && lake exe check)`.
   - Inspect [`lean/NavierStokesKernel/HelicalInvolution.lean`](lean/NavierStokesKernel/HelicalInvolution.lean): verifies `lamb_helical_factorization`, `helicity_flux_vanishes`, `waleffe_homochiral_plus_zero`, `waleffe_homochiral_minus_zero`, `waleffe_heterochiral_ppm`, `waleffe_heterochiral_mmp`, `waleffe_heterochiral_triangle_bound`, `chiral_surplus_conservation`, `one_half_closure_bound`, `parity_helicity_anticommute`, and `parity_symmetric_zero_helicity`.
2. **Exact Arithmetic + Arb Ball Enclosure + 3D Galerkin Conservation (`explore/verification/verify_helical_involution.py`):**
   - `NS1`: exact integer Lamb-helical identity + wrong-sign failing twin.
   - `NS2`: exact `(3, 4, 5)` Pythagorean Waleffe symbol (`0` homochiral, `±6, ±10, ±16` heterochiral) + unsigned averaged failing twin (`94 != 0`).
   - `NS3`: `python-flint` Arb enclosure on the thickened 6-mode frequency cubes (`d = 1/100`), proving paired critical flux strictly `> 6` while energy flux encloses `0`.
   - `NS4`: live aliasing-free 3D Galerkin RK4 evolution measuring chiral-surplus defect `< 1e-6` on true 3D NS vs. `> 0.1` on an explicit energy-preserving, helicity-breaking averaged failing twin.

3. **Return from the tests to the paper**
   - NS5 checks particular exponents and a nonzero complementary excursion. The general exponent argument uses Rolle's theorem.
   - NS6 uses 244 signed length rows and selects 64 for the structural test. Equality and chirality decide vanishing of the determinant. Its sign additionally needs the majority sign. The magnitude still differs between rows giving 4 and 12. Check the rank-one case and zero interaction amplitude in the paper.
   - NS7 checks actual Fourier terms, complementary forcing and four pairs of feasible costs and dual lower bounds. Lean checks the skew pairing and a lower bound for two triples sharing one vertex. The full minimization and the continuation argument are in the manuscript.
   - NS8 recomputes the spatial cubic coefficients at every displacement frequency and compares the signed sum with direct advection. NS9 integrates two Taylor series to radius 128 with rational remainder and tail bounds, tests the phase region in Arb and checks primal and dual values on a triangle.
   - NS10 checks a projected stress pairing on the three-mode field, the sign of the adjoint heat term and two removal rules on seven groups. The test mode in the stress calculation is prescribed. The seven groups are an algebraic example. Neither calculation assumes a singular trajectory.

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

The finite verifier replays the algebra and checks the sufficient margins. The [early-time regularity question](#open-target-arbitrary-data-early-trajectory) explains why results for a forced flow leave the unforced question open.
## Questions that change the argument

1. **How is the open obligation protected?** Change the domain or consequence inside the open remark. The eight mutation tests require rejection. An equally wrong statement copied consistently into every source would still need mathematical review.
2. **What does the averaged control establish?** Energy cancellation alone permits changing helicity. NS4 exhibits such a control. The proof for the physical equation uses the actual Lamb vector and curl. This experiment does not identify the control with Tao's full construction.
3. **Where does arbitrary data enter?** For fixed $a$ the return $u=v_a+U_{v_a}w_a(0)$ is exact. Even if $v_a(0)=0$, the omitted forcing can have nonzero curl. The estimate differentiates only total critical energy, so it may choose a different center at each time. Prove a bound uniform in the cutoff on the integrated minimum, or on its signed-cover alternative, to close the [open question](OPEN_STATEMENTS.md).
4. **Why is kinetic energy insufficient for the displayed deduction?** Leray controls the time integral of enstrophy. On parity-fixed runs the smaller helical dissipation is half the total dissipation, one derivative higher in its squared Fourier weight. The two-wave example and the balancing lift distinguish the restrictions on the initial field from the estimates required on a full trajectory.

5. **What changed in the time estimate?** Integrate on records of $A$, using $L(s)=(e+s)\log(e+s)$ for a concrete choice. Check the three rotation labels in the allowance and the integral of $Z\sqrt{2E}$ against the kinetic energy loss. The return here uses [Escauriaza, Seregin and Šverák, Theorem 1.4](https://www.mathnet.ru/links/9be8004cf2be198cd1f6f6011fa93ed7/rm609_eng.pdf#page=4). NS7 compares the weighted cut formula with direct enumeration at 48 settings. Changing rates at fixed incidence and fixed total demand changes the unpaid growth from 3 to 1. The missing estimate concerns that growth along actual trajectories.

6. **Do the spatial and spectral tests refer to the same event?** Fix one datum, cutoff and time. In Theorem 15, check the factor $8-4$ by changing variables on all of displacement space. In Theorem 16, the three exclusions each spend at most $\nu D/4$. The negative component stays in the integral even outside the region. Take the smaller remainder before integrating in time. No pointwise identification of a mode with a spatial pair is used.
7. **Who chooses the endpoints in Theorem 17?** The actual field selects the larger increment at each observation. The comparison field must satisfy all the resulting directions simultaneously. Check the adjoint sign, the positive-part penalty limit and why the fourth power can be integrated after replacing $q$ by its product with its length. The phase example needs an open neighborhood of the displacement because constraints hold almost everywhere. Its short interval for each cutoff gives no bound over an arbitrary horizon.

8. **What makes the earlier interval necessary?** The actual field realizes equality in every directed demand. The feasible line through the minimizer gives the exact gradient pairing $Q$. Check the discarded low modes against $E_0$, the last crossing against $Z_0$, and the time derivative against the projected equation. At each earlier time the simultaneous dyadic weights sum to at most $8Z$.
9. **What is paid for across removal rounds?** On the removed set each pair can be charged to the first layer that deletes an endpoint. Using the positive part bounds the removed mass. With signed terms the cross term with survivors can be negative. Telescope the differences of squared norms on the whole remaining set. The bound needed for that surviving norm is open.

10. **Does choosing the larger increment change the estimate?** For Theorem 20 expand the angular square before discarding either increment. Check the coefficients 14 and 4, the fourth-power integral over the original region, the equality at the minimizer and the factors $\alpha,\tau$. Compare complete estimates on the same record. In NS11 change a slot's address while keeping all its values, then check the cross terms of the summed load.

The phase change in Proposition 5 preserves oddness under global sign reversal and reverses flux. Theorem 8 and the parity return now share the product estimate. NS3 checks packet phases, NS6 checks the scalar comparison, and `chiral_product` and `chiral_product_saving` formalize the integer steps.
## Open target: arbitrary-data early trajectory

For arbitrary smooth mean-free divergence-free data on the periodic three-torus and every viscosity, establish a cutoff-uniform critical trajectory bound on the finite early interval ending at the deterministic time `T₀` in [Uniform late-time closure](docs/analysis/trajectory_return.md#4-unconditional-late-time-closure-for-every-initial-datum). A passing [full residual certificate](docs/analysis/trajectory_return.md#2-the-cutoff-uniform-trajectory-theorem), or a uniform one-sided bound on the signed high/high primitive, suffices; the earlier one-chirality criteria are also valid routes.

**Closed:** after T₀ the critical bound and integrated dissipation are uniform in every cutoff for all data. The explicit corrected heat family (including its critical perturbation ball) passes for all time. The full nonlinear multi-reference theorem also closes for arbitrarily many separated packets with amplitude proportional to frequency and unbounded initial Fourier-critical norm across the family. The amplification bound does not depend on dilation or the Galerkin cutoff. The critical bound follows for any particular finite trajectory whose full residual certificate passes. A certificate exists for any regular finite solution branch, but guaranteed success for arbitrary initial data on the early interval is not established.

**Further closed:** [arbitrary-amplitude nonlinear profiles in independent planes](docs/analysis/trajectory_return.md#arbitrary-amplitude-nonlinear-scenes-in-different-planes), [a reversible regular carrier for every datum](docs/analysis/trajectory_return.md#every-datum-has-a-lossless-regular-carrier), and [the all-data original-flow weighted chiral budget](docs/analysis/trajectory_return.md#6-an-all-data-signed-trajectory-bound-on-the-original-scene). The carrier preserves the entire normalized Fourier coefficient list but not the heat or nonlinear equation. The weighted budget has an exact moving-coordinate term and finite total variation; its weight is not bounded away from zero by the proof.

**Not closed:** universal *unweighted* passage through that early interval; an arbitrary datum has not been shown to admit a passing multiscale decomposition. Parity-fixed flow is a proper subscene, not equivalent to instantaneous zero helicity; proving the subscene alone does not prove the entire periodic problem. The [fixed-energy clipping obstruction](docs/analysis/high_high_signed_return.md) rules out substituting a clipped, unsigned production bound for the signed return. It does not disprove the signed criterion.

The [Clay problem statement](https://www.claymath.org/wp-content/uploads/2022/06/navierstokes.pdf) requires arbitrary smooth data for its periodic existence alternative.

**Scope, December 2026:** the [September 8 forced-breakdown announcement](https://openai.com/index/navier-stokes-solution/) addresses alternatives (C)/(D); [CMI's September 11 statement](https://www.claymath.org/news/navier-stokes-announcement/) describes an apparent settlement. The unforced periodic question here is different. This repository neither verifies nor disputes that announced proof.
