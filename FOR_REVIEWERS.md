# Review: results, questions and evidence

The manuscript proves criteria for arbitrary data. The estimate needed to apply them on every finite horizon remains open. The tools check finite examples, selected algebra and agreement of the recorded question.

## Evidence by method
1. **Pure-`Init` Lean 4 Kernel (`12` build jobs, `Init`, zero Mathlib, zero `sorry`, `warningAsError = true`):**
   - Run `(cd lean && lake build && lake exe check)`. The build checks the Lean declarations. The executable evaluates the critical weight at lengths $(3,4,5)$. The sign choices `+++`, `++−` and `−−+` give $0,-10,10$, respectively. NS2 below computes all eight choices independently.
   - Inspect [`lean/NavierStokesKernel/HelicalInvolution.lean`](lean/NavierStokesKernel/HelicalInvolution.lean): verifies `lamb_helical_factorization`, `helicity_flux_vanishes`, `waleffe_homochiral_plus_zero`, `waleffe_homochiral_minus_zero`, `waleffe_heterochiral_ppm`, `waleffe_heterochiral_mmp`, `waleffe_heterochiral_triangle_bound`, `chiral_surplus_conservation`, `one_half_closure_bound`, `parity_helicity_anticommute`, and `parity_symmetric_zero_helicity`.
2. **Exact Arithmetic + Arb Ball Enclosure + 3D Galerkin Conservation (`explore/verification/verify_helical_involution.py`):**
   - `NS1`: exact integer Lamb-helical identity + wrong-sign failing twin.
   - `NS2`: on lengths `(3, 4, 5)`, the Waleffe symbol vanishes for equal helicity signs and takes values `±6, ±10, ±16` for mixed signs. Replacing the signed length differences by sums gives 94 even in the equal-sign case.
   - `NS3`: Keep the three frequency packets and their magnitudes fixed. With positive-frequency phases `(1,1,i)` the center flux is 8. Changing the last phase to `(3+4i)/5` leaves all magnitudes fixed and gives 32/5. The interval lower bounds are respectively 6 and 24/5 at unit frequency scale. With `(i,−1,−i)` every ordered pairing has zero real contribution. Proposition 5 derives the phase factor for each contributing triad. NS4 also checks that conjugation at the negative frequency preserves a wave's helicity, while spatial parity exchanges the two helical sectors.
   - `NS4`: The original waves all have zero vertical frequency. Their frequency sums stay in that plane, so the mode $(1,0,1)$ stays empty. Adding a wave at $(0,0,1)$ makes that mode observable at time $0.2$. In both runs the chiral balance holds to within $10^{-6}$. Two controls preserve energy but drive the chiral sectors in opposite directions. For each one, integrating its contribution along its own trajectory predicts the signed change in the completed chiral surplus to within $10^{-5}$. The exact budget identity is `chiral_surplus_defect`. The continuation argument for a fluid solution is in the proof of the chiral-surplus theorem.

3. **Return from the tests to the paper**
   - NS5 checks particular exponents and a nonzero complementary excursion. The general exponent argument uses Rolle's theorem.
   - NS6 tests 64 sign assignments across 16 length triples. Equality of the first two lengths and chirality decide when the critical determinant vanishes in this table. Eight triples occur on the periodic cube. Only $(2,3,3)$ admits waves off a single line. Try $(2,0,0)$ and $(-1,2,2)$, whose sum has length 3. On this triple chirality alone decides vanishing of the determinant. Actual transfer also depends on the field. The paper derives the distinction, and the verifier enumerates the integer vectors.
     On that same $(2,3,3)$ lattice triad, NS3 holds the three modal energies and phases fixed. One choice of divergence-free polarizations gives pairings $(0,-48,48)$. The equal-length modes exchange energy while the critical sum stays zero. A second choice gives $(-32,0,32)$ and critical sum 32. With real phases each pairing vanishes. The paper gives the vectors so the three cases can be checked by hand.
     The majority sign also matters for the sign of a nonzero determinant. The algebraic examples giving 4 and 12 have lengths $(1,2,2)$ and $(1,3,3)$ respectively; neither has a periodic lattice realization. When all signed lengths coincide, the conservation constraints leave a plane of transfers on which every radial flux vanishes.
   - NS7 checks actual Fourier terms, complementary forcing and four pairs of feasible costs and dual lower bounds. Lean checks the skew pairing and a lower bound for two triples sharing one vertex. The full minimization and the continuation argument are in the manuscript.
   - NS8 recomputes the spatial cubic coefficients at every displacement frequency and compares the signed sum with direct advection. NS9 integrates two Taylor series to radius 128 with rational remainder and tail bounds, tests the phase region in Arb and checks primal and dual values on a triangle.
   - NS10 checks a projected stress pairing on the three-mode field, the sign of the adjoint heat term and two removal rules on seven groups. The test mode in the stress calculation is prescribed. The seven groups are an algebraic example. Neither calculation assumes a singular trajectory.
   - NS11 keeps every measured increment fixed. Adding a vector orthogonal to the test field to one observation leaves its value unchanged. The weighted sum of fourth powers stays 974, and the sum of the individual squared loads also stays fixed. Yet the cost of meeting the observations together increases: the changed load has different inner products with the others. Run `python3 -B explore/verification/verify_parity_return.py` to see both exact costs. The last line reports this finite example; Theorem 20 gives the field estimate.

## Reproduce the trajectory estimate

Read [the finite certificate](docs/analysis/trajectory_return.md), then run:

```sh
python3 -OB explore/verification/verify_trajectory_return.py
python3 -OB explore/verification/verify_high_high_signed_return.py
```

Check the full residual beyond the reference cutoff, the skew-commutator estimate, the interface Schur enclosure, and the first nonlinear heat return. The explicit three-dimensional interacting family has a strict rational global error margin; the general certificate is complete on the regular branch, not guaranteed on every datum. These are analytic proofs with finite arithmetic replay, not new Lean analytic theorems. A failed certificate is not a blowup finding.

The trajectory verifier evaluates the signed commutator with nonzero triad flux, includes the forcing between packets, and checks the budgets for 1 through 100 packets. In the [full nonlinear return](docs/analysis/trajectory_return.md#full-nonlinear-return-arbitrarily-many-separated-packets-at-amplitude-proportional-to-frequency), isolate each exact Galerkin packet, check the sum of *all* cross interactions, and derive the uniform critical estimate directly. The continuum proof works for arbitrary finite packet counts, not just the enumerated counts; insufficient separation fails only the sufficient test.

## Which flows satisfy the estimate?

- [Arbitrary-amplitude planar scenes](docs/analysis/trajectory_return.md#arbitrary-amplitude-nonlinear-scenes-in-different-planes): test rank-two Fourier embeddings, planar vorticity cancellation, parabolic scaling and all ordered cross-return budgets.
- [Every datum's regular carrier](docs/analysis/trajectory_return.md#every-datum-has-a-lossless-regular-carrier): check the swap on occupied as well as empty destinations, conjugacy failure already for the heat generator, and the exact cross heat integrals.
- [Original-data changing coordinate](docs/analysis/trajectory_return.md#6-an-all-data-signed-trajectory-bound-on-the-original-scene): test the weighted enstrophy derivative, the chiral product rule and total-variation estimate, and the scalar failing twin for stripping denominators. The failing twin is not a Navier–Stokes solution.

The finite verifier replays the algebra and checks the sufficient margins. The [early-time regularity question](#open-target-arbitrary-data-early-trajectory) explains why results for a forced flow leave the unforced question open.
## Questions that change the argument

1. **How is the open obligation protected?** Change the domain or consequence inside the open remark. The eight mutation tests require rejection. An equally wrong statement copied consistently into every source would still need mathematical review.
2. **How can a perturbation preserve the energy balance and still change helicity?** In NS4 the cubic term adds a multiple of each helical sector weighted by the squared norm of the opposite sector, with opposite signs. Its two energy contributions cancel. Curl reverses the sign in the negative sector, so the two helicity contributions have the same sign whenever both sectors are occupied. Reversing the perturbation reverses that sign. The verifier follows both trajectories. The proof for the physical equation uses its own Lamb vector and curl.
3. **Where does arbitrary data enter?** For fixed $a$ the return $u=v_a+U_{v_a}w_a(0)$ is exact. Even if $v_a(0)=0$, the omitted forcing can have nonzero curl. The estimate differentiates only total critical energy, so it may choose a different center at each time. Prove a bound uniform in the cutoff on the integrated minimum, or on its signed-cover alternative, to close the [open question](OPEN_STATEMENTS.md).
4. **Why is kinetic energy insufficient for the displayed deduction?** Leray controls the time integral of enstrophy. On parity-fixed runs the smaller helical dissipation is half the total dissipation, one derivative higher in its squared Fourier weight. The two-wave example and the balancing lift distinguish the restrictions on the initial field from the estimates required on a full trajectory.

5. **What changed in the time estimate?** Integrate on records of $A$, using $L(s)=(e+s)\log(e+s)$ for a concrete choice. Check the three rotation labels in the allowance and the integral of $Z\sqrt{2E}$ against the kinetic energy loss. The return here uses [Escauriaza, Seregin and Šverák, Theorem 1.4](https://www.mathnet.ru/links/9be8004cf2be198cd1f6f6011fa93ed7/rm609_eng.pdf#page=4). NS7 compares the weighted cut formula with direct enumeration at 48 settings. Changing rates at fixed incidence and fixed total demand changes the unpaid growth from 3 to 1. The missing estimate concerns that growth along actual trajectories.

6. **Do the spatial and spectral tests refer to the same event?** Fix one datum, cutoff and time. In Theorem 15, check the factor $8-4$ by changing variables on all of displacement space. In Theorem 16, the three exclusions each spend at most $\nu D/4$. The negative component stays in the integral even outside the region. Take the smaller remainder before integrating in time. No pointwise identification of a mode with a spatial pair is used.
7. **Who chooses the endpoints in Theorem 17?** The actual field selects the larger increment at each observation. The comparison field must satisfy all the resulting directions simultaneously. Check the adjoint sign, the positive-part penalty limit and why the fourth power can be integrated after replacing $q$ by its product with its length. The phase example needs an open neighborhood of the displacement because constraints hold almost everywhere. Its short interval for each cutoff gives no bound over an arbitrary horizon.

8. **What makes the earlier interval necessary?** The actual field realizes equality in every directed demand. The feasible line through the minimizer gives the exact gradient pairing $Q$. Check the discarded low modes against $E_0$, the last crossing against $Z_0$, and the time derivative against the projected equation. At each earlier time the simultaneous dyadic weights sum to at most $8Z$.
9. **What is paid for across removal rounds?** On the removed set each pair can be charged to the first layer that deletes an endpoint. Using the positive part bounds the removed mass. With signed terms the cross term with survivors can be negative. Telescope the differences of squared norms on the whole remaining set. The bound needed for that surviving norm is open.

10. **Does choosing the larger increment change the estimate?** For Theorem 20 expand the angular square before discarding either increment. Check the coefficients 14 and 4, the fourth-power integral over the original region, the equality at the minimizer and the factors $\alpha,\tau$. Compare complete estimates on the same record. In NS11 change a slot's address while keeping all its values, then check the cross terms of the summed load.

For the product estimate in Theorem 8, NS6 checks the scalar comparison. The Lean declarations `chiral_product` and `chiral_product_saving` formalize its integer steps.

## Open target: arbitrary-data early trajectory

The [canonical open statement](OPEN_STATEMENTS.md#open-target-openns_endpoint) specifies the exact integrated dissipation estimate on every finite horizon and its cutoff uniformity. The [late-time proof, finite residual certificate and weighted estimates](docs/analysis/trajectory_return.md) and the [signed high/high obstruction](docs/analysis/high_high_signed_return.md) retain their actual hypotheses. The finite certificate and weighted bound do not on their own establish the arbitrary-data unweighted estimate.

**Scope, December 2026:** the [September 8 forced-breakdown announcement](https://openai.com/index/navier-stokes-solution/) addresses alternatives (C)/(D); [CMI's September 11 statement](https://www.claymath.org/news/navier-stokes-announcement/) describes an apparent settlement. The unforced periodic question here is different. This repository neither verifies nor disputes that announced proof.

## Errata

- **2026-12-14 (Initial release):** Caught and corrected sign convention in `waleffe_heterochiral_ppm` (`W_crit(k, p, q; 1, 1, -1) = 2*q*(k - p)`) during pure-`Init` Lean 4 verification before initial commit.

- **2026-12-18:** Parity-fixed implies zero helicity, not conversely. The completed chiral budget remains conserved while instantaneous helicity can leave zero; see the exact heat-mode witnesses in [trajectory return](docs/analysis/trajectory_return.md#helicity-zero-is-not-a-parity-predicate). The open target now explicitly concerns arbitrary data rather than suggesting parity is sufficient.
- **2026-12-18:** The cofactor transfer line requires rank two of the energy/helicity rows. The rank-one case has a two-dimensional admissible algebraic kernel; radial spectral flux still vanishes by energy conservation. The two-reader packing determines the critical symbol in its declared scene, not the nonzero value of a realized triad transfer.
- **2026-12-15.** The original endpoint conflated parity symmetry, zero initial helicity and unrestricted data. A pair of circular waves has $H(0)=0$ and $H'(0)=-6\nu$. The revised manuscript returns the complementary field explicitly and proves a criterion on all data. Its uniform estimate remains open. The triad argument now treats coincident signed lengths, zero amplitudes and admissible structural questions separately. The gate now compares the entire open remark to the dependency record and reader page.

## Questions and verification reports

The project opened [the early-time flow question](https://github.com/TheCosmicPattern/navier-stokes/issues/1) and [the question about excursions across scales](https://github.com/TheCosmicPattern/navier-stokes/issues/2). Add evidence about either estimate to its thread. For a discrepancy in a finite example, include the revision, the command, the field you supplied and the value you expected. For instance, NS4 distinguishes a mode that remains empty in the planar field from the same mode after a vertical wave is added. [Report a different result or a proof objection.](https://github.com/TheCosmicPattern/navier-stokes/issues/new/choose)
