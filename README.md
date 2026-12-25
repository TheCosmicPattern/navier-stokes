# Navier–Stokes — Chiral Balance, Exact Helical Flux & Nonlinear Trajectory Bounds

> **Navigation:** [`TheCosmicPattern`](https://github.com/TheCosmicPattern/TheCosmicPattern) › [Scene Atlas: Missing relation becomes next calculation](https://github.com/TheCosmicPattern/TheCosmicPattern/blob/main/ATLAS.md#when-the-missing-relation-becomes-the-next-calculation) › **`navier-stokes`** · [Trajectory Return](docs/analysis/trajectory_return.md) · [Worked Example](examples/worked_run.py) · [Open Statements](OPEN_STATEMENTS.md) · Peers: [`relational-distinction`](https://github.com/TheCosmicPattern/relational-distinction) · [`axioms`](https://github.com/TheCosmicPattern/axioms) · [`collatz`](https://github.com/TheCosmicPattern/collatz) · [`yang-mills`](https://github.com/TheCosmicPattern/yang-mills)

**The two helical halves of a 3D incompressible flow receive exactly the same nonlinear critical-energy transfer (`−Π/2`), even when their magnitudes differ.** Their signed energy-plus-dissipation difference is conserved, controlling only `min(D_+, D_-)` closes Prodi–Serrin smoothness, and keeping every nonlinear cross-interaction yields explicit unbounded-energy globally regular 3D families alongside unweighted square-root flux bounds uniform across every Galerkin cutoff. The equality of the transfers does not identify the participating fields: their distinct magnitudes, dissipation and cross-interactions remain relevant to continuation. Pairs a pure-`Init` Lean 4 kernel, Arb ball enclosures, exact spectral verifiers, and an `amsart` manuscript while keeping arbitrary-data unweighted regularity explicitly isolated in [`OPEN_STATEMENTS.md`](OPEN_STATEMENTS.md).

---

## Outstanding Findings

Every theorem below carries a Lean 4 proof, Arb enclosure, or exact verifier (`./verify_all.sh`); uniform unweighted regularity for arbitrary smooth periodic data remains explicitly open:

| Finding | Bottom-Line Verified Result | Verification | Source |
|---|---|---|---|
| **Exact Zero Homochiral Transfer (`Thm 1–2`)** | Helical Lamb factorization $\Pi(u) = -2\int(\Lambda u_+ \times \Lambda u_-)\cdot u$ proves homochiral stretching vanishes identically and both chiral halves receive exact equal flux **`−Π/2`**, conserving $A_+(T)+\nu\int D_+ - (A_-(T)+\nu\int D_-) = H(0)$. | Lean 4 (`lamb_helical_factorization`) + `NS1, NS4` | [`arxiv_submission/NavierStokes_Residual.tex`](arxiv_submission/NavierStokes_Residual.tex) · [`lean/NavierStokesKernel/HelicalInvolution.lean`](lean/NavierStokesKernel/HelicalInvolution.lean) |
| **One-Chirality Smoothness Closure (`Thm 3, 8`)** | Controlling **only `min(D_+, D_-)`** in $L^1_t$ (or one chirality in $L^4_t\dot{H}^1$) bounds both halves and closes Prodi–Serrin $(4,6)$ smoothness; Leray-coupled one-chirality enstrophy closure removes exponential growth (`thm:ns_one_chirality_enstrophy_closure`). | Lean 4 (`one_half_closure_bound`, `one_chirality_enstrophy_closure_step`) + `NS6` | [`docs/analysis/trajectory_return.md`](docs/analysis/trajectory_return.md) |
| **Unbounded-Energy Globally Regular 3D Families** | Retaining exact nonlinear residuals yields explicit 3D globally regular families with kinetic energy growing like $N$ and critical energy like $N^2$, plus arbitrarily many separated packets bounded by $\exp(m/7 + 1/8)$ independent of dilation/cutoff, each admitting a critical-norm perturbation ball. | Analytic proof + rational certificate (`< 12%` error budget) + `verify_trajectory_return.py` | [`docs/analysis/trajectory_return.md`](docs/analysis/trajectory_return.md#full-nonlinear-return-arbitrarily-many-separated-packets-at-amplitude-proportional-to-frequency) |
| **Same Modal Energies, Opposite Flux (`+4 → −12`) & `(5,5,8)` Sign Dichotomy** | At $\nu = 1/108$, reversing a 3-mode velocity preserves every mode's energy and squared second difference while flipping critical energy rate from **`+4` to `−12`**; identical `(5,5,8)` Fourier shell lengths admit zero or nonzero triad weights according to sign placement (`NS5`, `helical_chirality_sign_and_lock`); thickened 6-mode cubes prove $-\Pi(u_K)/D(u_K) \ge c\sqrt{K}$ (ruling out static energy-sphere bounds). | Exact spectral check + Arb ball enclosure `NS3, NS5` + Lean 4 (`ns_equal_length_sign_placement_dichotomy`, `helical_chirality_sign_and_lock`) | [`arxiv_submission/NavierStokes_Residual.tex`](arxiv_submission/NavierStokes_Residual.tex#L977-L1015) · [`SCENE.md`](SCENE.md) |
| **Overlapping-History & Shear-Rank Bounds (`Thm 15–20`)** | Kinetic energy bounds total record mass removed across **all overlapping rounds** by $8kE_0/\nu$; sum-time shear Gram rank determines occupied shell counts with no assumed finite support bound; unweighted square-root flux bounds hold uniformly across every Galerkin cutoff. | Lean 4 + `NS7–NS11` (`verify_parity_return.py`) | [`docs/analysis/trajectory_return.md`](docs/analysis/trajectory_return.md#unweighted-signed-flux-distribution-and-the-cost-of-a-high-enstrophy-excursion) · [`OPEN_STATEMENTS.md`](OPEN_STATEMENTS.md) |

```bash
python3 -B examples/worked_run.py    # < 0.1s concrete tour + failing twin
./verify_all.sh                      # manifest, numerical/exact suites, Lean 4, Arb, PDF & DAG in _site/
```

*(Requires Python 3, NumPy, `python-flint`, the Lean toolchain in `lean/lean-toolchain`, and Tectonic for the full build.)*

[Full nonlinear trajectory theorem](docs/analysis/trajectory_return.md) · [Work a small example](examples/worked_run.py) · [Review and verification](FOR_REVIEWERS.md) · [Open statements](OPEN_STATEMENTS.md)

---

## 1. Three Aspects of Trajectory Return

### A. Instantaneous Helical Balance & Phase Ambiguity (`Theorems 1–3, 8; Propositions 4–5`)

Split any mean-zero divergence-free velocity field $u$ on $\mathbb{T}^3 = (\mathbb{R}/2\pi\mathbb{Z})^3$ into right-handed and left-handed helical halves $u = u_+ + u_-$ ($\mathrm{curl}\, u_\pm = \pm\Lambda u_\pm$).

1. **Pure heterochiral stretching (`Theorem 1`):**
   $$\Pi(u) \;=\; \mathrm{Re}\langle \Lambda u, (u\cdot\nabla)u\rangle \;=\; -2\int_{\mathbb{T}^3} (\Lambda u_+ \times \Lambda u_-) \cdot (u_+ + u_-)\,dx.$$
2. **Exact chiral-surplus conservation (`Theorem 2`):** Subtracting $\dot{A}_+ + \nu D_+ = -\frac{1}{2}\Pi$ and $\dot{A}_- + \nu D_- = -\frac{1}{2}\Pi$ cancels the nonlinearity identically:
   $$A_+(T) + \nu\int_0^T D_+(t)\,dt \;=\; H(0) + A_-(T) + \nu\int_0^T D_-(t)\,dt.$$
   At any finite-time critical blowup, continuation forces the sum to diverge so the accumulated ratio tends to `1`, even while instantaneous energies differ.
3. **One-half helical dissipation closure (`Theorem 3`):**
   $$\sup_{0 \le t \le T} A(t) \;\le\; A(0)\exp\!\left(\frac{4 C_S^6}{\nu}\int_0^T \min\bigl(D_+(t), D_-(t)\bigr)\,dt\right).$$
   The helicity-breaking control in `NS4` loses this balance. Theorem 8 sharpens the same-trajectory cost via $Z_+ Z_-$, saving $\min(Z_+, Z_-)^2$ pointwise (halving parity-fixed cost).
4. **Why modal energies never settle phase or sign (`Propositions 4–5`):** Spatial parity $P_{\mathrm{par}}u(x) = -u(-x)$ anticommutes with $V$, locking $A_+ \equiv A_-$ on parity-fixed flows. In the 3-mode reversal (`+4 → −12`), the forward field selects point pairs differing by `≥ 5/2` in a fixed direction that the reversed field drops. Helicity can start at `0` with $H'(0) = -6\nu$, and two smooth flows can match in every frequency's energy for all time and arbitrarily many initial helicity derivatives yet diverge later. [One common reflection centre](docs/analysis/trajectory_return.md#which-actual-fourier-phases-admit-one-reflection) exists at modewise least cost iff the Fourier phases obey every integer frequency relation — separating two exact shears with identical energy and helicity for all time by reflected dissipation costs `0` vs. `63/64` (connected directly to [`relational-distinction` Theorem 2C(4)](https://github.com/TheCosmicPattern/relational-distinction/blob/main/RH_UNIFIED_MANUSCRIPT.md)).

### B. Nonlinear Multi-Packet & Regular-Carrier Returns

| What changes? | What closes? |
| :--- | :--- |
| [Independent planar scenes](docs/analysis/trajectory_return.md#arbitrary-amplitude-nonlinear-scenes-in-different-planes) | Arbitrary individual amplitudes, all nonlinear cross interactions, global unweighted bound independent of dilation. |
| [Reversible Fourier-pair swaps](docs/analysis/trajectory_return.md#every-datum-has-a-lossless-regular-carrier) | Every smooth datum admits a regular carrier preserving its exact critical Fourier norm; the swaps do not intertwine Navier–Stokes (same reversible-reading ≠ reversible-evolution law as [`axioms`](https://github.com/TheCosmicPattern/axioms)). |
| [No change of datum](docs/analysis/trajectory_return.md#6-an-all-data-signed-trajectory-bound-on-the-original-scene) | Uniform total variation of both weighted completed chiral budgets, retaining the moving-coordinate return; unweighted original-data regularity is not inferred from either the weighted budget or the carrier. |

A smooth reference controls larger Galerkin systems only when its full equation residual and cross-packet frequencies are kept intact ([`verify_trajectory_return.py`](explore/verification/verify_trajectory_return.py); see [`high_high_signed_return.md`](docs/analysis/high_high_signed_return.md) for why clipping cannot replace the native signed return). Deterministic late-time bounds hold for all data; covering arbitrary early trajectories remains open. On exact unforced shears, [sum-time energy Gram rank determines occupied-shell counts](docs/analysis/trajectory_return.md#let-the-energy-readings-discern-how-many-shells-are-occupied) without assuming a finite support bound, and energy plus helicity recover the occupied frequencies and chiral energies.

### C. Backward History Tracking (`Theorems 15–20`)

Tracking a hypothetical singularity backward proceeds in three coupled steps (while [the uniform time estimate remains open](OPEN_STATEMENTS.md)):

1. **Shared-mode records:** Two Fourier triples sharing one mode can cost `1/2` to cover where naive separate counting yields a false lower bound of `2/3`; at new records, allocating growing transfers within modal allowances costs at most $\sqrt{3}(2E_0)^{3/2}/(6\nu)$.
2. **Moving reflection centers (`Theorems 15–17, 20`):** Reflecting about each center makes the odd part drive a linear evolution for the even part; returning the even part preserves feedback lost on symmetric inputs. [Theorems 15–17](https://thecosmicpattern.github.io/navier-stokes/NavierStokes_Residual.pdf#nameddest=thm:increments) bound gradient energy required across selected pairs, while [Theorem 20](https://thecosmicpattern.github.io/navier-stokes/NavierStokes_Residual.pdf#nameddest=thm:whole) retains both increments and angular load at every selected center.
3. **Overlapping histories (`Theorems 18–19`):** Each high-cost record selects a test of the preceding flow; [Theorems 18–19](https://thecosmicpattern.github.io/navier-stokes/NavierStokes_Residual.pdf#nameddest=thm:history) cap total removed record mass across overlapping rounds by $8kE_0/\nu$. Bounding how much growth mutually supporting histories can sustain remains open.

---

## 2. Theorem Ledger & Standing

| Label | Result | Standing | Machine Check |
| :--- | :--- | :--- | :--- |
| `thm:helical_factor` | Helical Lamb factorization $\Pi(u) = -2\int(\Lambda u_+\times\Lambda u_-)\cdot u$ & equal flux $-\Pi/2$ | **unconditional** | Lean 4 (`lamb_helical_factorization`) + `NS1` |
| `thm:chiral_surplus` | Equal incoming flux preserves the difference of the two accumulated totals | **unconditional** | Lean checks the budget identity. NS4 measures the signed change under unequal fluxes. The [continuation proof](https://thecosmicpattern.github.io/navier-stokes/NavierStokes_Residual.pdf#nameddest=thm:chiral_surplus) establishes the limiting ratio. |
| `thm:one_half_closure` | One-half helical dissipation closure ($\int \min(D_+, D_-) < \infty$ or $u_- \in L^4_t\dot{H}^1$) | **unconditional** | Lean 4 (`one_half_closure_bound`) + Prodi–Serrin |
| `prop:waleffe_d4` | Waleffe critical symbol ($0$ homochiral, $\le 2\lvert q\rvert^2$ heterochiral) & $P_{\mathrm{par}}V=-VP_{\mathrm{par}}$ | **unconditional** | Lean 4 (`waleffe_*`, `parity_helicity_anticommute`) + `NS2` |
| `prop:cubes` | Thickened 6-mode solenoidal cubes: $-\Pi(u_K)/D(u_K) \ge c\sqrt{K}$ | **unconditional** | Arb ball enclosure `NS3` (`d = 1/100`) |
| `thm:ns_vandermonde_excursion` | All-exponent Vandermonde uniqueness ($s=1/2$ flat vs. $s=1$ nonzero), heterochiral sign-lock, & chiral excursion | **unconditional** | Lean 4 (`waleffe_homochiral_enstrophy_vandermonde`, `waleffe_heterochiral_sign_lock`, `helical_chirality_sign_and_lock`) + `NS5` |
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

## 3. Navigation & Peer Repositories

- **Manuscript & Review:** [`arxiv_submission/NavierStokes_Residual.tex`](arxiv_submission/NavierStokes_Residual.tex) · [`FOR_REVIEWERS.md`](FOR_REVIEWERS.md) · [Which measurements distinguish two flows with the same energy?](SCENE.md)
- **Lean 4 & Verifiers:** [`lean/NavierStokesKernel/HelicalInvolution.lean`](lean/NavierStokesKernel/HelicalInvolution.lean) · [`verify_helical_involution.py`](explore/verification/verify_helical_involution.py) · [NS7–NS11 (`verify_parity_return.py`)](explore/verification/verify_parity_return.py)
- **Governance & Open Frontier:** [`OPEN_STATEMENTS.md`](OPEN_STATEMENTS.md) · [`docs/governance/THEOREM_DAG.json`](docs/governance/THEOREM_DAG.json) · [`NOTATION.md`](NOTATION.md) · [Corrections](FOR_REVIEWERS.md#errata) · [Outside reports](FOR_REVIEWERS.md#questions-and-verification-reports)
- **Peers across [`TheCosmicPattern`](https://github.com/TheCosmicPattern):** Shares changing-carrier returns, shear Gram-rank observations, and the `190`-theorem bare-`Init` Lean 4 core (pinned via [`lean/lakefile.toml`](lean/lakefile.toml) and verified in [`lean/Main.lean`](lean/Main.lean), including `stereoscopic_sum_diff_coboundary_and_local_shift_separation` and `mask61_visible_zero_full_carry_and_five_component_involution` — the exact evaluation-order parallel where recording collapsed modal energies without signed chiral flux mirrors recording reduced digits without carries — mapped in [`CROSS_KERNEL_MAP.md`](https://github.com/TheCosmicPattern/relational-distinction/blob/main/lean/CROSS_KERNEL_MAP.md)) with [`relational-distinction`](https://github.com/TheCosmicPattern/relational-distinction) and [`axioms`](https://github.com/TheCosmicPattern/axioms), alongside [`collatz`](https://github.com/TheCosmicPattern/collatz) and [`yang-mills`](https://github.com/TheCosmicPattern/yang-mills).

[Explore connected scenes](https://github.com/TheCosmicPattern/TheCosmicPattern/blob/main/ATLAS.md#when-the-missing-relation-becomes-the-next-calculation) · [Precipitated Offset Differential Relations](https://github.com/TheCosmicPattern/TheCosmicPattern/blob/main/ATLAS.md#precipitated-offset-differential-relations-across-the-seven-kernels) · [Workshop Root (`TheCosmicPattern`)](https://github.com/TheCosmicPattern/TheCosmicPattern)
