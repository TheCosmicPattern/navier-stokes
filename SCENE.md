# Scene-as-Carrier Audit — 3D Periodic Navier–Stokes

Following the **Scene-Quantification (Scene-as-Carrier) Principle** ([`collatz/CARRIER_BIAS.md`](https://github.com/TheCosmicPattern/collatz/blob/main/CARRIER_BIAS.md)) and the **Packing-Distance Calculus** ([`relational-distinction`](https://github.com/TheCosmicPattern/relational-distinction), Corollary 2G.1):

- **Native Scene:** Real mean-zero solenoidal velocity fields on $\mathbb{T}^3 = (\mathbb{R}/2\pi\mathbb{Z})^3$ equipped with the Leray projector $P$, fractional Laplacian $\Lambda = (-\Delta)^{1/2}$, unitary helical involution $V = \Lambda^{-1}\operatorname{curl}$ ($V^2 = I$), and spatial parity $P_{\mathrm{par}}u(x) = -u(-x)$ ($P_{\mathrm{par}}V = -VP_{\mathrm{par}}$).
- **Packing-Distance Functional:** $\mathcal{S}_V(\Lambda^{1/2}u) = \|P_-\Lambda^{1/2}u\|_2^2 = 2A_-$, measuring squared distance from the homochiral packing subspace $\mathrm{Fix}(V)$ where instantaneous critical flux vanishes identically.
- **Retired Carriers (Explicitly Rejected):**
  1. Scalar Boolean/XOR mode transfers (torsion obstruction onto $\mathbb{T}^3$, cannot enforce $\operatorname{div} u = 0$);
  2. Profinite inverse limits (totally disconnected topology $\neq \mathbb{T}^3 / \mathbb{R}^3$);
  3. Flat energy-only readings ignoring helicity (blind to the difference between true 3D Navier–Stokes and Tao's averaged blowup equations);
  4. Arbitrary-subinterval $h \downarrow 0$ unit-energy-sphere bounds (refuted unconditionally by `Proposition 5` thickened cubes).

## Scene–Reading–Target–Offset–Failing-Twin Map

| Admissible Scene | Reading / Operator | Target | Preserved Offset / Law | Explicit Failing Twin |
| :--- | :--- | :--- | :--- | :--- |
| $\mathcal{H}_{\mathrm{sol}}(\mathbb{T}^3)$ | Helical involution $V = \Lambda^{-1}\operatorname{curl}$ | Critical flux $\Pi(u)$ | $\Pi = -2\int(\Lambda u_+ \times \Lambda u_-)\cdot u$; equal flux $-\Pi/2$ | Wrong sign ($\omega_+ + \omega_-$) collapses LHS to $0 \neq$ RHS (`NS1`) |
| Solenoidal Fourier triads | Waleffe sign triple $(s_k, s_p, s_q)$ | Triad weight $W_{\mathrm{crit}}$ | Homochiral $= 0$; heterochiral $= \pm 2|q|(|k|-|p|) \le 2|q|^2$ | Unsigned/averaged triad gives $W = 94 \neq 0$ (`NS2`) |
| Unit kinetic sphere $\|u\|_2=1$ | Static $t=0$ flux ratio $-\Pi/D$ | Uniform tail absorption | Sharp annular scaling $K^{1/2-s}$ (`Prop. 5`) | Thickened 6-mode cubes certified $> 6K^2$ in Arb (`NS3`) |
| 3D Galerkin trajectories | Twin chiral totals $A_\pm + \nu\int D_\pm$ | One-half regularity closure | Exact surplus lock $A_+ + \nu\int D_+ = H(0) + A_- + \nu\int D_-$ | Energy-preserving helicity-breaking flow breaks lock by $>0.1$ (`NS4`) |
| All Sobolev scales $s \ge 0$ & chiral blocks | Vandermonde $W_s$ & excursion $P_+[B,A]P_+$ | Curvature dissolution | Unique positive flat scale $s = 1/2$; $W_1/W_{1/2} = (x+z)(y+z)/(2z) > 0$; isosceles $x=y \implies W_s=0$ | Commuting diagonal blocks miss cross-chiral excursion (`NS5`) |
| 10-interrogative resonant triad scene | Everted $3\times 3$ cofactor determinant $\det[1;\; s_j k_j;\; \phi(k_j)]$ | Minimal-packing critical symbol & $\dot{H}^{3/2}$ ratio | Equal chiral pump $\dot{E}_{1/2}^+ = \dot{E}_{1/2}^-$; unique 2-reader minimal packing `('WHERE','WHICH')` (`L1c`, grounded in Cysouw/Idiatov/Haspelmath/Reiter) | Dropping helicity yields $+2 \ne 0$ homochiral critical flux (`NS6`) |
| Leray-coupled chiral enstrophy scene | Young absorption + Leray $\int_0^T Z\,dt \le E_0/\nu$ | Non-exponential global regularity | Linear critical bound $A(T)+\frac{\nu}{2}\int D \le A(0) + \frac{2 C_S^2 C_6^2 E_0}{\nu^2}\sup_t \min(Z_+, Z_-)$ (`Thm 8`) | Requires simultaneous blowup of both $Z_+, Z_-$ (`NS6`) |
| Parity-symmetric sector | $D_4$ anticommutator $P_{\mathrm{par}}V = -VP_{\mathrm{par}}$ | Parity-fixed regularity (a proper subscene) | Isolates exact open frontier $\sup_t \min(Z_+, Z_-)$ / $\int_0^T \min(D_+, D_-)\,dt < \infty$ | Tracked `open` in `THEOREM_DAG.json` (`LTX-0`) |
| Finite reference in the actual 3D Fourier scene | Full residual, signed mixed form and initial omitted tail | Uniform critical error at every larger cutoff | [Strict residual budget, Schur interface and signed high/high primitive](docs/analysis/trajectory_return.md) | Restricting the equation residual to the reference support can invent zero; a failed certificate is not a PDE counterexample |
| Three-dimensional fast heat modes | Returned first nonlinear forcing | Global corrected-reference family, large kinetic and critical energy | Exact first forcing cancellation; the next residual is payable | Plain heat reference can leave an unbounded residual at the same scale |
| Arbitrarily many full nonlinear Fourier-lattice packets | Exact packet equations, all cross-residuals, signed critical commutator | Global critical amplification independent of dilation and cutoff | [Full multi-reference closure](docs/analysis/trajectory_return.md#full-nonlinear-return-arbitrarily-many-separated-packets-at-amplitude-proportional-to-frequency) | Insufficient separation fails the conservative budget; the arbitrary-data partition is not inferred |
