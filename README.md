# Navier–Stokes — Chiral Balance, Exact Helical Flux & Nonlinear Trajectory Bounds

**The two helical halves of any 3D incompressible Navier–Stokes flow receive the exact same nonlinear critical-energy transfer (`−Π/2` each) at every instant — homochiral interactions contribute identically zero — so controlling one chirality alone bounds both and closes Prodi–Serrin smoothness.** This repository pairs a pure-`Init` Lean 4 kernel, Arb ball enclosures, exact spectral verifiers, and an `amsart` manuscript covering chiral conservation, explicit unbounded-energy globally regular 3D families, and moving-center trajectory bounds, while keeping arbitrary-data unweighted regularity explicitly isolated in [`OPEN_STATEMENTS.md`](OPEN_STATEMENTS.md).

## Headline Findings

Every theorem below is paired with a Lean 4 proof, Arb enclosure, or exact verifier (`./verify_all.sh`); universal unweighted regularity for arbitrary smooth periodic data remains explicitly open.

| Finding | Bottom-Line Result | Verification | Source |
|---|---|---|---|
| **Exact Zero Homochiral Transfer (`Thm 1–2`)** | Helical Lamb factorization $\Pi(u) = -2\int(\Lambda u_+ \times \Lambda u_-)\cdot u$ proves homochiral stretching vanishes identically and both chiral halves receive exact equal flux **`−Π/2`**, conserving the signed energy-plus-dissipation difference $A_+(T)+\nu\int D_+ - (A_-(T)+\nu\int D_-) = H(0)$. | Lean 4 (`lamb_helical_factorization`) + `NS1, NS4` | [`arxiv_submission/NavierStokes_Residual.tex`](arxiv_submission/NavierStokes_Residual.tex) · [`lean/NavierStokesKernel/HelicalInvolution.lean`](lean/NavierStokesKernel/HelicalInvolution.lean) |
| **One-Chirality Smoothness Closure (`Thm 3, 8`)** | Controlling **only `min(D_+, D_-)`** in $L^1_t$ (or one chirality in $L^4_t\dot{H}^1$) bounds both halves and closes Prodi–Serrin $(4,6)$ smoothness; Leray-coupled one-chirality enstrophy closure removes exponential growth (`thm:ns_one_chirality_enstrophy_closure`). | Lean 4 (`one_half_closure_bound`, `one_chirality_enstrophy_closure_step`) + `NS6` | [`docs/analysis/trajectory_return.md`](docs/analysis/trajectory_return.md) |
| **Unbounded-Energy Globally Regular 3D Families** | Carrying exact nonlinear residuals constructs fully 3D globally regular families with kinetic energy growing like $N$ and critical energy like $N^2$, plus arbitrarily many separated packets bounded by $\exp(m/7 + 1/8)$ independent of dilation/cutoff, each with an explicit critical-norm perturbation ball. | Analytic proof + rational certificate (`<12%` error budget) + `verify_trajectory_return.py` | [`docs/analysis/trajectory_return.md`](docs/analysis/trajectory_return.md#full-nonlinear-return-arbitrarily-many-separated-packets-at-amplitude-proportional-to-frequency) |
| **Same Modal Energies, Opposite Flux (`+4 → −12`)** | In an explicit 3-mode example at $\nu = 1/108$, reversing the velocity keeps every mode's energy and squared second difference identical while flipping critical energy rate from **`+4` to `−12`**; thickened 6-mode cubes prove $-\Pi(u_K)/D(u_K) \ge c\sqrt{K}$ (ruling out static energy-sphere bounds). | Exact spectral check + Arb ball enclosure `NS3` | [`arxiv_submission/NavierStokes_Residual.tex`](arxiv_submission/NavierStokes_Residual.tex#L977-L1015) · [`SCENE.md`](SCENE.md) |
| **Overlapping-History & Shear-Rank Bounds (`Thm 15–20`)** | Kinetic energy bounds total record mass removed across **all overlapping rounds** by $8kE_0/\nu$; sum-time shear Gram rank determines occupied shell counts with no assumed finite support bound; and unweighted square-root flux bounds hold uniformly across every Galerkin cutoff. | Lean 4 + `NS7–NS11` (`verify_parity_return.py`) | [`docs/analysis/trajectory_return.md`](docs/analysis/trajectory_return.md#unweighted-signed-flux-distribution-and-the-cost-of-a-high-enstrophy-excursion) · [`OPEN_STATEMENTS.md`](OPEN_STATEMENTS.md) |

Combining the two actual chiral gradient readings gives [an unweighted square-root flux integral](docs/analysis/trajectory_return.md#unweighted-signed-flux-distribution-and-the-cost-of-a-high-enstrophy-excursion) uniform at every Galerkin cutoff for every smooth datum, strengthening the previous $4/9$ power bound without asserting a bound on full signed accumulation. Helicity itself can start at zero with $H'(0)=-6\nu$. Two smooth periodic flows can even agree in every frequency's energy for all time and in any prescribed finite number of initial helicity derivatives, yet disagree later in helicity.

Keep every nonlinear interaction, not merely the individual wave packets. Arbitrary-amplitude profiles in different planes admit a global critical bound; every smooth datum has a reversible, norm-preserving regular carrier; even the original arbitrary-data flow admits an all-time weighted chiral budget. Universal unweighted regularity of the original unforced periodic flow remains unproved here.

In the [three-mode example](https://github.com/TheCosmicPattern/navier-stokes/blob/25cca0a/arxiv_submission/NavierStokes_Residual.tex#L977-L1015), reversing the velocity preserves every mode’s energy and every squared second difference. At viscosity $1/108$ the rate of change of critical energy goes from $4$ to $-12$. The first field selects pairs of points whose velocities differ by at least $5/2$ in a specified direction. The reversed field drops those observations.

[The uniform time estimate remains open](OPEN_STATEMENTS.md). The paper follows a possible singularity back through the flow in three steps.

1. **Which interactions drive a new record?** Two Fourier triples sharing one mode can cost $1/2$ to cover. Counting the shared loads separately gives a false lower bound of $2/3$. At new records, assigning growing transfers to modes within their allowances costs at most $\sqrt{3}(2E_0)^{3/2}/(6\nu)$ in the transformed record integral. Finite cuts give the exact remainder before opposing transfers and viscosity.
2. **Where do the differences occur?** Reflect the flow about each center. Its odd part determines a linear evolution for the even part given the initial field. Returning the even part retains the feedback that disappears on symmetric inputs. A bound on the integrated dissipation of the odd part would suffice even with a different center at each time. [Theorems 15–17](https://thecosmicpattern.github.io/navier-stokes/NavierStokes_Residual.pdf#nameddest=thm:increments) measure how much gradient energy one field needs to satisfy all the selected pairs together. [Theorem 20](https://thecosmicpattern.github.io/navier-stokes/NavierStokes_Residual.pdf#nameddest=thm:whole) keeps both increments at every selected center. The angular factor and the joint load give a second cost. Compare the complete bounds before choosing the history to follow.
3. **When were they built?** Each sufficiently costly record selects a test of the preceding flow. [Theorems 18–19](https://thecosmicpattern.github.io/navier-stokes/NavierStokes_Residual.pdf#nameddest=thm:history) follow those tests through overlapping intervals. At threshold $k$, kinetic energy bounds the record mass removed over **all rounds together** by $8kE_0/\nu$. The remaining question is how much growth the mutually supporting histories can sustain.

Run `./verify_all.sh` with Python 3, NumPy, python-flint, the Lean toolchain in `lean/lean-toolchain` and Tectonic. The run checks the manifest, numerical and exact examples, Lean, companion copies and open statement, then builds the PDF and dependency graph in `_site/`.

On an exact unforced shear, [energy readings determine the occupied-shell count](docs/analysis/trajectory_return.md#let-the-energy-readings-discern-how-many-shells-are-occupied) whenever their sum-time Gram rank is deficient, even without an assumed finite support bound. Energy and helicity together then recover the occupied frequencies and chiral energies.

[Full nonlinear trajectory theorem](docs/analysis/trajectory_return.md) · [Work a small example](examples/worked_run.py) · [Review and verification](FOR_REVIEWERS.md) · [Open statements](OPEN_STATEMENTS.md)

## Start here: three ways to return the trajectory

| What changes? | What closes? |
| --- | --- |
| [Independent planar scenes](docs/analysis/trajectory_return.md#arbitrary-amplitude-nonlinear-scenes-in-different-planes) | Arbitrary individual amplitudes, all nonlinear cross interactions, a global unweighted bound independent of dilation. |
| [Reversible Fourier-pair swaps](docs/analysis/trajectory_return.md#every-datum-has-a-lossless-regular-carrier) | Every smooth datum has a regular carrier preserving its exact critical Fourier norm; the swaps do not intertwine the equation. |
| [No change of datum](docs/analysis/trajectory_return.md#6-an-all-data-signed-trajectory-bound-on-the-original-scene) | Uniform total variation of both weighted completed chiral budgets, with the moving-coordinate return explicitly retained. |

The unweighted original-data target is not inferred from the weighted result or the carrier.

## Keep the entire nonlinear evolution of every packet

The [full nonlinear multi-reference theorem](docs/analysis/trajectory_return.md#full-nonlinear-return-arbitrarily-many-separated-packets-at-amplitude-proportional-to-frequency) evolves every fast packet with its own exact Galerkin dynamics and returns ALL cross interactions to a cutoff-uniform signed critical bound. For arbitrarily many separated packets, amplitude grows like frequency rather than its square root. The initial Fourier-critical norm can grow without limit, yet the critical amplification is bounded by $\exp(m/7+1/8)$, with $m$ the number of packets and no dependence on their dilation or the Galerkin cutoff. A fixed positive Fourier-critical perturbation neighborhood is admitted for each $m$. The previous first-correction theorem and its distinct Sobolev neighborhood remain valid.

A smooth reference is useful only if its full equation residual and the interactions it omits are retained. The [cutoff-uniform trajectory return](docs/analysis/trajectory_return.md) gives a rigorous bound on every larger Galerkin system, including the signed high/high primitive. Carry the first nonlinear residual back into a new reference and an explicit fully three-dimensional family becomes globally regular with kinetic energy growing like $N$ and critical energy like $N^2$ across its data. The certificate also admits a fixed critical-norm perturbation ball. The explicit rational error budget is less than 12% of the threshold; the [trajectory verifier](explore/verification/verify_trajectory_return.py) replays the finite constructions, including the nonzero force at a frequency generated by interaction between packets. A deterministic late-time bound holds for all data, but coverage of every arbitrary early trajectory is still open. See the [signed production obstruction](docs/analysis/high_high_signed_return.md) for why clipping cannot be substituted for the native signed return.

## 1. The Idea in One Minute

Split any mean-zero divergence-free velocity field $u$ on $\mathbb{T}^3 = (\mathbb{R}/2\pi\mathbb{Z})^3$ into its right-handed and left-handed helical halves $u = u_+ + u_-$ ($\operatorname{curl} u_\pm = \pm\Lambda u_\pm$). Then:

1. **Pure heterochiral stretching (`Theorem 1`):**
   $$\Pi(u) \;=\; \operatorname{Re}\langle \Lambda u, (u\cdot\nabla)u\rangle \;=\; -2\int_{\mathbb{T}^3} (\Lambda u_+ \times \Lambda u_-) \cdot (u_+ + u_-)\,dx,$$
   so homochiral interactions contribute identically zero, and both chiral halves receive the **exact same** nonlinear flux $-\frac{1}{2}\Pi(u)$ at every instant.
2. **Exact chiral-surplus conservation (`Theorem 2`):** Subtracting $\dot{A}_+ + \nu D_+ = -\frac{1}{2}\Pi$ and $\dot{A}_- + \nu D_- = -\frac{1}{2}\Pi$ cancels the nonlinearity identically:
   $$A_+(T) + \nu\int_0^T D_+(t)\,dt \;=\; H(0) + A_-(T) + \nu\int_0^T D_-(t)\,dt.$$
   Each total includes the energy at time $T$ and the dissipation accumulated up to $T$. Their difference is $H(0)$. At a finite-time critical blowup the continuation argument forces their sum to diverge, so their ratio tends to one. The instantaneous energies can still differ.
3. **One-half helical dissipation closure (`Theorem 3`):**
   $$\sup_{0 \le t \le T} A(t) \;\le\; A(0)\exp\!\left(\frac{4 C_S^6}{\nu}\int_0^T \min\bigl(D_+(t), D_-(t)\bigr)\,dt\right).$$
   Controlling only $\min(D_+, D_-)$ in $L^1_t$ (or only one chirality in $L^4_t\dot{H}^1$) bounds **both** halves and closes Prodi–Serrin $(4, 6)$ smoothness and uniqueness. The explicit helicity-breaking control in NS4 loses the chiral balance.
4. **$D_4$ parity lock & instantaneous obstruction (`Propositions 4–5`):** Spatial parity $P_{\mathrm{par}}u(x) = -u(-x)$ anticommutes with $V$ ($P_{\mathrm{par}}V = -V P_{\mathrm{par}}$), locking $A_+ \equiv A_-$ along parity-fixed trajectories, while thickened 6-mode solenoidal frequency cubes prove $-\Pi(u_K)/D(u_K) \ge c\sqrt{K}$ (certified in Arb ball arithmetic), ruling out static energy-sphere bounds and isolating the exact open regularity frontier.

```bash
python3 -B examples/worked_run.py    # < 0.1s concrete tour + failing twin
./verify_all.sh                      # full 5-stage verification gate
```

---

## What stays the same when the phase changes?

In Proposition 5, multiplying the first two positive frequency packets by $i$ and using conjugates at negative frequencies makes the field odd. Reversing the resulting field keeps spatial parity and every modal energy, but reverses the cubic flux. The same scalar data therefore allow opposite fluxes and different initial rates of change of $A$. [Theorem 2C(4)](https://github.com/TheCosmicPattern/relational-distinction/blob/main/RH_UNIFIED_MANUSCRIPT.md) asks which target these readings determine.

[One common reflection centre](docs/analysis/trajectory_return.md#which-actual-fourier-phases-admit-one-reflection) exists at the modewise least cost precisely when the actual frequency phases satisfy every integer relation among their frequencies. Two exact shear solutions can have identical energy and helicity for all time and nevertheless have reflected dissipation costs of `0` and `63/64` at time zero. The phase discrepancy has its own quantitative lower bound.

Theorem 8 uses both estimates on **the same trajectory**. The integral cost $Z_+Z_-$ saves exactly $\min(Z_+,Z_-)^2$ pointwise over the earlier integrand. This halves the cost on parity-fixed trajectories. Both tests require the same integrability. [The open estimate](OPEN_STATEMENTS.md) still needs control over time for each datum.

## 2. Theorem Ledger & Standing

| Label | Result | Standing | Machine Check |
| :--- | :--- | :--- | :--- |
| `thm:helical_factor` | Helical Lamb factorization $\Pi(u) = -2\int(\Lambda u_+\times\Lambda u_-)\cdot u$ & equal flux $-\Pi/2$ | **unconditional** | Lean 4 (`lamb_helical_factorization`) + `NS1` |
| `thm:chiral_surplus` | Equal incoming flux preserves the difference of the two accumulated totals | **unconditional** | Lean checks the budget identity. NS4 measures the signed change under unequal fluxes. The [continuation proof](https://thecosmicpattern.github.io/navier-stokes/NavierStokes_Residual.pdf#nameddest=thm:chiral_surplus) establishes the limiting ratio. |
| `thm:one_half_closure` | One-half helical dissipation closure ($\int \min(D_+, D_-) < \infty$ or $u_- \in L^4_t\dot{H}^1$) | **unconditional** | Lean 4 (`one_half_closure_bound`) + Prodi–Serrin |
| `prop:waleffe_d4` | Waleffe critical symbol ($0$ homochiral, $\le 2\lvert q\rvert^2$ heterochiral) & $P_{\mathrm{par}}V=-VP_{\mathrm{par}}$ | **unconditional** | Lean 4 (`waleffe_*`, `parity_helicity_anticommute`) + `NS2` |
| `prop:cubes` | Thickened 6-mode solenoidal cubes: $-\Pi(u_K)/D(u_K) \ge c\sqrt{K}$ | **unconditional** | Arb ball enclosure `NS3` (`d = 1/100`) |
| `thm:ns_vandermonde_excursion` | All-exponent Vandermonde uniqueness ($s=1/2$ flat vs. $s=1$ nonzero), heterochiral sign-lock, & chiral excursion | **unconditional** | Lean 4 (`waleffe_homochiral_enstrophy_vandermonde`, `waleffe_heterochiral_sign_lock`) + `NS5` |
| `thm:ns_ten_interrogative_eversion` | Everted $3\times 3$ triad determinant $\dot\Phi = \lambda\det[1;\; s_j k_j;\; \phi(k_j)]$, equal chiral pump, $\dot{H}^{3/2}$ ratio, & minimal packing (Cysouw/Idiatov/Haspelmath/Reiter) | **unconditional** | Lean 4 (`triad_det3_*`, `chiral_harmonic_packing_split`) + `NS6` (`verify_ten_interrogative_eversion.py`) |
| `thm:ns_one_chirality_enstrophy_closure` | Non-exponential Leray-coupled one-chirality enstrophy closure ($A(T)+\frac{\nu}{2}\int D \le A(0) + \frac{2 C_S^2 C_6^2 E_0}{\nu^2}\sup_t \min(Z_+, Z_-)$) | **unconditional** | Lean 4 (`young_absorption_enstrophy_bound`, `one_chirality_enstrophy_closure_step`) + `NS6` |
| `thm:ns_trajectory_return` | Full residual plus signed mixed form controls every larger Galerkin cutoff | **conditional criterion** | [Proof and exact replay](docs/analysis/trajectory_return.md) |
| `thm:ns_returned_family` | Global regularity for an explicit unbounded-energy fully 3D family, with a perturbation ball | **unconditional stated family** | [Proof and rational certificate](docs/analysis/trajectory_return.md#3-carry-the-residual-into-a-new-trajectory) |
| `thm:ns_multi_reference` | Full nonlinear residuals of many exact references; uniform signed critical bound | **conditional criterion** | [Analytic proof and exact replay](docs/analysis/trajectory_return.md#full-nonlinear-return-arbitrarily-many-separated-packets-at-amplitude-proportional-to-frequency) |
| `thm:ns_many_packets` | Arbitrarily many separated nonlinear packets, amplitude proportional to frequency; scale-independent critical amplification | **unconditional stated family** | [Explicit proof and exact budget](docs/analysis/trajectory_return.md#full-nonlinear-return-arbitrarily-many-separated-packets-at-amplitude-proportional-to-frequency) |
| `thm:ns_late_return` | Common deterministic late-time critical and integrated dissipation bounds for all cutoffs | **unconditional** | [Proof](docs/analysis/trajectory_return.md#4-unconditional-late-time-closure-for-every-initial-datum) |
| `thm:ns_planar_packets` | Globally interacting nonlinear planes of arbitrary individual amplitude | **unconditional stated family** | [Proof and exact replay](docs/analysis/trajectory_return.md#arbitrary-amplitude-nonlinear-scenes-in-different-planes) |
| `thm:ns_regular_carrier` | A reversible rearrangement preserves the initial sum of normalized Fourier amplitudes. The resulting solution satisfies a bound uniform in cutoff and time. | **unconditional for the rearranged data** | [Proof and comparison of the two evolutions](docs/analysis/trajectory_return.md#every-datum-has-a-lossless-regular-carrier) |
| `thm:ns_weighted_return` | Original-data weighted chiral total variation, uniform in time and cutoff | **unconditional** | [Proof and exact moving-coordinate identity](docs/analysis/trajectory_return.md#6-an-all-data-signed-trajectory-bound-on-the-original-scene) |
| `thm:parity_return` | Recover arbitrary data via the parity equation with memory. Centers may change in the estimate. | **unconditional** | NS7 checks feedback and 16 translations. |
| `thm:cover` | Signed transfer cover with a viscous allowance | **unconditional** | NS7 and Lean `skew_transfer_pair` |
| `cor:dual` | Least cost equals the largest normalized squared load certificate | **unconditional** | NS7 and Lean `shared_mode_dual` for two triples |
| `cor:return` | Equivalence with continuation through each finite horizon | **unconditional** | Analytic proof in the paper |
| `prop:balance` | Sharp cost and limiting distance of zero-helicity lifts. With $d$ known shear radii the first $d$ moments decide persistent zero | **unconditional** | NS7 tests equality, strict gaps and moment inversion on 2–17 radii |
| `thm:records` | Growth at new records, energy allowance and the exact remaining integral | **unconditional** | Analytic proof, NS7 checks a physical triad and 48 finite assignment problems |
| `thm:increments` | The second difference weights both signed production and viscous loss | **unconditional** | NS8 checks 24 triads, NS9 encloses two radial integrals. Lean checks the cubic identity. |
| `thm:joint_records` | Kinetic energy pays for restricting the record integral to simultaneous spatial and Fourier requirements | **unconditional** | Lean checks the comparison of remainders. The proof integrates the energy identity. |
| `thm:pairs` | Minimum gradient cost of the directed pairs, its dual and the required dissipation fraction | **unconditional** | NS9 checks the phase region and two finite dual certificates. The continuum proof is analytic. |
| `thm:history` | Signed production before high-cost records and a bound on overlapping intervals | **unconditional** | NS10 and Lean check the heat cancellation. The interval argument is analytic. |
| `thm:overlap` | Remove records by their positive overlaps or retain signs in the squared norm | **unconditional** | NS10 compares both rules on seven groups. Lean checks the signed identity. |
| `thm:whole` | Sum both increment loads over the full region and return the resulting field to the earlier intervals | **unconditional** | NS11 checks the angular identity and two finite configurations with identical slot values. The time bound remains open. |
| `open:ns_endpoint` | Bound the integrated minimum cost uniformly in the cutoff for every smooth datum | **open** | LTX-0 checks agreement of the statement across files |

---

## 3. Navigation

- **Manuscript:** [`arxiv_submission/NavierStokes_Residual.tex`](arxiv_submission/NavierStokes_Residual.tex)
- **Reviewer Guide:** [`FOR_REVIEWERS.md`](FOR_REVIEWERS.md)
- [Which measurements distinguish two flows with the same energy?](SCENE.md)
- **Pure-`Init` Lean 4 Kernel:** [`lean/NavierStokesKernel/HelicalInvolution.lean`](lean/NavierStokesKernel/HelicalInvolution.lean)
- **Exact + Arb + Galerkin Verifier:** [`explore/verification/verify_helical_involution.py`](explore/verification/verify_helical_involution.py)
- **Moving centers, dual certificates and velocity differences:** [NS7–NS11](explore/verification/verify_parity_return.py)
- **Governance & Open Frontier:** [`OPEN_STATEMENTS.md`](OPEN_STATEMENTS.md) · [`docs/governance/THEOREM_DAG.json`](docs/governance/THEOREM_DAG.json) · [`NOTATION.md`](NOTATION.md) · [Corrections](FOR_REVIEWERS.md#errata) · [Outside reports](FOR_REVIEWERS.md#outside-reports)

Part of the [Relational Distinction](https://github.com/TheCosmicPattern/relational-distinction) & [Collatz](https://github.com/TheCosmicPattern/collatz) verified mathematical repository architecture.

[Explore connected scenes](https://github.com/TheCosmicPattern/TheCosmicPattern/blob/main/ATLAS.md#when-the-missing-relation-becomes-the-next-calculation) · [Workshop map](https://github.com/TheCosmicPattern/TheCosmicPattern).
