# Navier–Stokes — chiral balance and nonlinear trajectory bounds

**The two helical halves of a 3D incompressible flow receive exactly the same nonlinear critical-energy transfer, even when their magnitudes differ.** The signed energy-plus-dissipation difference is conserved. This makes the native interactions—not merely a scalar energy balance—available for further inference.

Keep every nonlinear interaction, not merely the individual wave packets. Arbitrary-amplitude profiles in different planes admit a global critical bound; every smooth datum has a reversible, norm-preserving regular carrier; even the original arbitrary-data flow admits an all-time weighted chiral budget. Universal unweighted regularity of the original unforced periodic flow remains unproved here.

On an exact unforced shear, [energy readings determine the occupied-shell count](docs/analysis/trajectory_return.md#let-the-energy-readings-discern-how-many-shells-are-occupied) whenever their sum-time Gram rank is deficient, even without an assumed finite support bound. Energy and helicity together then recover the occupied frequencies and chiral energies.

[Full nonlinear trajectory theorem](docs/analysis/trajectory_return.md) · [Work a small example](examples/worked_run.py) · [Review and verification](FOR_REVIEWERS.md) · [Open statements](OPEN_STATEMENTS.md)

Verify: `./verify_all.sh` (Lean 4 algebra, exact arithmetic and Galerkin checks, manifest, PDF and theorem ledger).

## Start here: three ways to return the trajectory

| What changes? | What closes? |
| --- | --- |
| [Independent planar scenes](docs/analysis/trajectory_return.md#arbitrary-amplitude-nonlinear-scenes-in-different-planes) | Arbitrary individual amplitudes, all nonlinear cross interactions, a global unweighted bound independent of dilation. |
| [Reversible Fourier-pair swaps](docs/analysis/trajectory_return.md#every-datum-has-a-lossless-regular-carrier) | Every smooth datum has a regular carrier preserving its exact critical Fourier norm; the swaps do not intertwine the equation. |
| [No change of datum](docs/analysis/trajectory_return.md#6-an-all-data-signed-trajectory-bound-on-the-original-scene) | Uniform total variation of both weighted completed chiral budgets, with the moving-coordinate return explicitly retained. |

The unweighted original-data target is not inferred from the weighted result or the carrier.

## Keep the entire nonlinear evolution of every packet

The [full nonlinear multi-reference theorem](docs/analysis/trajectory_return.md#full-nonlinear-return-arbitrarily-many-separated-packets-at-amplitude-proportional-to-frequency) evolves every fast packet with its own exact Galerkin dynamics and returns ALL cross interactions to a cutoff-uniform signed critical bound. For arbitrarily many separated packets, amplitude grows like frequency rather than its square root. The initial Fourier-critical norm can grow without limit, yet the critical amplification is bounded by $\exp(m/7+1/8)$, with $m$ the number of packets and no dependence on their dilation or the Galerkin cutoff. A fixed positive Fourier-critical perturbation neighborhood is admitted for each $m$. The previous first-correction theorem and its distinct Sobolev neighborhood remain valid.

A smooth reference is useful only if its full equation residual and the interactions it omits are retained. The [cutoff-uniform trajectory return](docs/analysis/trajectory_return.md) gives a rigorous bound on every larger Galerkin system, including the signed high/high primitive. Carry the first nonlinear residual back into a new reference and an explicit fully three-dimensional family becomes globally regular with kinetic energy growing like $N$ and critical energy like $N^2$ across its data. The certificate also admits a fixed critical-norm perturbation ball. The explicit rational error budget is less than 12% of the threshold; 32,997 exact arithmetic checks replay the constructions, coordinate returns and failing twins (not the continuum proof). A deterministic late-time bound holds for all data, but coverage of every arbitrary early trajectory is still open. See the [signed production obstruction](docs/analysis/high_high_signed_return.md) for why clipping cannot be substituted for the native signed return.

## 1. The Idea in One Minute

Split any mean-zero divergence-free velocity field $u$ on $\mathbb{T}^3 = (\mathbb{R}/2\pi\mathbb{Z})^3$ into its right-handed and left-handed helical halves $u = u_+ + u_-$ ($\operatorname{curl} u_\pm = \pm\Lambda u_\pm$). Then:

1. **Pure heterochiral stretching (`Theorem 1`):**
   $$\Pi(u) \;=\; \operatorname{Re}\langle \Lambda u, (u\cdot\nabla)u\rangle \;=\; -2\int_{\mathbb{T}^3} (\Lambda u_+ \times \Lambda u_-) \cdot (u_+ + u_-)\,dx,$$
   so homochiral interactions contribute identically zero, and both chiral halves receive the **exact same** nonlinear flux $-\frac{1}{2}\Pi(u)$ at every instant.
2. **Exact chiral-surplus conservation (`Theorem 2`):** Subtracting $\dot{A}_+ + \nu D_+ = -\frac{1}{2}\Pi$ and $\dot{A}_- + \nu D_- = -\frac{1}{2}\Pi$ cancels the nonlinearity identically:
   $$A_+(T) + \nu\int_0^T D_+(t)\,dt \;=\; H(0) + A_-(T) + \nu\int_0^T D_-(t)\,dt.$$
   No single-chirality singularity can occur: any finite-time blowup at $T^*$ forces both chiral totals to diverge at the exact same rate with difference locked to $H(0)$.
3. **One-half helical dissipation closure (`Theorem 3`):**
   $$\sup_{0 \le t \le T} A(t) \;\le\; A(0)\exp\!\left(\frac{4 C_S^6}{\nu}\int_0^T \min\bigl(D_+(t), D_-(t)\bigr)\,dt\right).$$
   Controlling only $\min(D_+, D_-)$ in $L^1_t$ (or only one chirality in $L^4_t\dot{H}^1$) bounds **both** halves and closes Prodi–Serrin $(4, 6)$ smoothness and uniqueness. Every helicity-breaking averaged model fails this mechanism.
4. **$D_4$ parity lock & instantaneous obstruction (`Propositions 4–5`):** Spatial parity $P_{\mathrm{par}}u(x) = -u(-x)$ anticommutes with $V$ ($P_{\mathrm{par}}V = -V P_{\mathrm{par}}$), locking $A_+ \equiv A_-$ on the parity-fixed sector (strictly stronger than instantaneous $H=0$), while thickened 6-mode solenoidal frequency cubes prove $-\Pi(u_K)/D(u_K) \ge c\sqrt{K}$ (certified in Arb ball arithmetic), ruling out static energy-sphere bounds and isolating the exact open regularity frontier.

```bash
python3 -B examples/worked_run.py    # < 0.1s concrete tour + failing twin
./verify_all.sh                      # full 5-stage verification gate
```

---

## 2. Theorem Ledger & Standing

| Label | Result | Standing | Machine Check |
| :--- | :--- | :--- | :--- |
| `thm:helical_factor` | Helical Lamb factorization $\Pi(u) = -2\int(\Lambda u_+\times\Lambda u_-)\cdot u$ & equal flux $-\Pi/2$ | **unconditional** | Lean 4 (`lamb_helical_factorization`) + `NS1` |
| `thm:chiral_surplus` | Exact chiral-surplus conservation & forced twin-blowup lock | **unconditional** | Lean 4 (`chiral_surplus_conservation`) + `NS4` |
| `thm:one_half_closure` | One-half helical dissipation closure ($\int \min(D_+, D_-) < \infty$ or $u_- \in L^4_t\dot{H}^1$) | **unconditional** | Lean 4 (`one_half_closure_bound`) + Prodi–Serrin |
| `prop:waleffe_d4` | Waleffe critical symbol ($0$ homochiral, $\le 2|q|^2$ heterochiral) & $P_{\mathrm{par}}V=-VP_{\mathrm{par}}$ | **unconditional** | Lean 4 (`waleffe_*`, `parity_helicity_anticommute`) + `NS2` |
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
| `thm:ns_regular_carrier` | Every smooth datum has a norm-preserving involutive regular carrier | **unconditional carrier theorem** | [Proof and heat-generator failing twin](docs/analysis/trajectory_return.md#every-datum-has-a-lossless-regular-carrier) |
| `thm:ns_weighted_return` | Original-data weighted chiral total variation, uniform in time and cutoff | **unconditional** | [Proof and exact moving-coordinate identity](docs/analysis/trajectory_return.md#6-an-all-data-signed-trajectory-bound-on-the-original-scene) |
| `open:ns_endpoint` | Trajectory-coupled bound on $\sup_t \min(Z_+, Z_-)$ or $\int_0^T \min(D_+, D_-)\,dt$ for arbitrary smooth data on the early interval | **open** | Explicitly isolated (`LTX-0` enforced) |

---

## 3. Navigation

- **Manuscript:** [`arxiv_submission/NavierStokes_Residual.tex`](arxiv_submission/NavierStokes_Residual.tex)
- **Reviewer Guide (10-minute audit):** [`FOR_REVIEWERS.md`](FOR_REVIEWERS.md)
- **Scene-as-Carrier Audit & Failing Twins:** [`SCENE.md`](SCENE.md)
- **Pure-`Init` Lean 4 Kernel:** [`lean/NavierStokesKernel/HelicalInvolution.lean`](lean/NavierStokesKernel/HelicalInvolution.lean)
- **Exact + Arb + Galerkin Verifier:** [`explore/verification/verify_helical_involution.py`](explore/verification/verify_helical_involution.py)
- **Governance & Open Frontier:** [`OPEN_STATEMENTS.md`](OPEN_STATEMENTS.md) · [`docs/governance/THEOREM_DAG.json`](docs/governance/THEOREM_DAG.json) · [`NOTATION.md`](NOTATION.md) · [`ERRATA.md`](ERRATA.md) · [`OUTSIDE_REPORTS.md`](OUTSIDE_REPORTS.md)

Part of the [Relational Distinction](https://github.com/TheCosmicPattern/relational-distinction) & [Collatz](https://github.com/TheCosmicPattern/collatz) verified mathematical repository architecture.

[Explore connected scenes](https://github.com/TheCosmicPattern/TheCosmicPattern/blob/main/ATLAS.md#when-the-missing-relation-becomes-the-next-calculation) · [Workshop map](https://github.com/TheCosmicPattern/TheCosmicPattern).
