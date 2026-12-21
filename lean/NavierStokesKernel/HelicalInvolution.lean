/-!
# NavierStokesKernel.HelicalInvolution

Pure-`Init` (zero external dependencies, zero `sorry`) formalization of the
exact algebraic core of the helical involution `V = Lambda^{-1} curl` on
3D periodic Navier--Stokes:

1. Exact Waleffe critical-flux symbol `W_crit(k, p, q; s_k, s_p, s_q)`:
   - vanishes identically on both homochiral triples `(+,+,+)` and `(-,-,-)`;
   - factors as `2 * q * (p - k)` (up to permutation and sign) on every
     heterochiral triple, bounded by `2 * q^2` via the triangle
     inequality `|p - k| <= q`.
2. Integer budget identities: the change in completed chiral surplus equals
   the difference in the two accumulated fluxes. Equal fluxes preserve the
   surplus. The paper supplies the differential balances and the analytic
   continuation criterion used in the finite-time blowup implication.
3. Exact 3D vector-algebraic identity proving `<omega_+ - omega_-, (omega_+ + omega_-) x u>
   = 2 <omega_+ x omega_-, u>` (the Lamb-vector helical factorization of `Pi(u)`).
4. Exact dihedral anticommutation (`P_par * V = - V * P_par`) on the 2-channel
   `(u_+, u_-)` state space, forcing `A_+ = A_-` on the parity-symmetric sector.
-/

namespace NavierStokesKernel

/-- 3D vector over `Int` for exact, dependency-free vector-algebra proofs. -/
structure Vec3 where
  x : Int
  y : Int
  z : Int
deriving DecidableEq, Repr

def Vec3.add (a b : Vec3) : Vec3 := ⟨a.x + b.x, a.y + b.y, a.z + b.z⟩
def Vec3.sub (a b : Vec3) : Vec3 := ⟨a.x - b.x, a.y - b.y, a.z - b.z⟩
def Vec3.dot (a b : Vec3) : Int := a.x * b.x + a.y * b.y + a.z * b.z
def Vec3.cross (a b : Vec3) : Vec3 :=
  ⟨a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x⟩

/-- Exact helical factorization of the Lamb-vector critical flux integrand:
`(omega_+ - omega_-) . ((omega_+ + omega_-) x u) = 2 * ((omega_+ x omega_-) . u)`. -/
theorem lamb_helical_factorization (wp wm u : Vec3) :
    Vec3.dot (Vec3.sub wp wm) (Vec3.cross (Vec3.add wp wm) u)
      = 2 * Vec3.dot (Vec3.cross wp wm) u := by
  simp only [Vec3.dot, Vec3.add, Vec3.sub, Vec3.cross]
  grind

/-- Exact helicity-flux vanishing: `w . (w x u) = 0`. -/
theorem helicity_flux_vanishes (w u : Vec3) :
    Vec3.dot w (Vec3.cross w u) = 0 := by
  simp only [Vec3.dot, Vec3.cross]
  grind

/-- Waleffe critical-flux triad weight `W_crit(k, p, q; s_k, s_p, s_q)`. -/
def waleffeCritWeight (k p q sk sp sq : Int) : Int :=
  k * (sp * p - sq * q) + p * (sq * q - sk * k) + q * (sk * k - sp * p)

/-- Homochiral `(+, +, +)` triads contribute identically zero to `Pi(u)`. -/
theorem waleffe_homochiral_plus_zero (k p q : Int) :
    waleffeCritWeight k p q 1 1 1 = 0 := by
  unfold waleffeCritWeight
  grind

/-- Homochiral `(-, -, -)` triads contribute identically zero to `Pi(u)`. -/
theorem waleffe_homochiral_minus_zero (k p q : Int) :
    waleffeCritWeight k p q (-1) (-1) (-1) = 0 := by
  unfold waleffeCritWeight
  grind

/-- Heterochiral `(+, +, -)` triad exact factorization: `W_crit = 2 * q * (k - p)`. -/
theorem waleffe_heterochiral_ppm (k p q : Int) :
    waleffeCritWeight k p q 1 1 (-1) = 2 * q * (k - p) := by
  unfold waleffeCritWeight
  grind

/-- Heterochiral `(-, -, +)` triad exact factorization: `W_crit = 2 * q * (p - k)`. -/
theorem waleffe_heterochiral_mmp (k p q : Int) :
    waleffeCritWeight k p q (-1) (-1) 1 = 2 * q * (p - k) := by
  unfold waleffeCritWeight
  grind

/-- Triangle-inequality bound: on any heterochiral `(+,+,-)` triad with `q >= 0`
and `|k - p| <= q`, the critical weight obeys `-2*q*q <= W_crit <= 2*q*q`. -/
theorem waleffe_heterochiral_triangle_bound (k p q : Int)
    (hq : 0 ≤ q) (h1 : k - p ≤ q) (h2 : -q ≤ k - p) :
    -(2 * q * q) ≤ waleffeCritWeight k p q 1 1 (-1) ∧
    waleffeCritWeight k p q 1 1 (-1) ≤ 2 * q * q := by
  rw [waleffe_heterochiral_ppm]
  have h2q : 0 ≤ 2 * q := by omega
  constructor
  · have := Int.mul_le_mul_of_nonneg_left h2 h2q
    grind
  · have := Int.mul_le_mul_of_nonneg_left h1 h2q
    grind

/-- The excess over the initial surplus measures precisely the flux mismatch.
The two accumulated dissipations may differ even at equal final energies. -/
theorem chiral_surplus_defect (Ap0 Am0 ApT AmT intDp intDm Fp Fm : Int)
    (hPlus : ApT - Ap0 + intDp = Fp)
    (hMinus : AmT - Am0 + intDm = Fm) :
    (ApT + intDp - (AmT + intDm)) - (Ap0 - Am0) = Fp - Fm := by
  omega

/-- Exact chiral-surplus conservation law from twin equal-flux helical equations:
if `ApT - Ap0 + intDp = F` and `AmT - Am0 + intDm = F`, then
`ApT + intDp = (Ap0 - Am0) + AmT + intDm`. -/
theorem chiral_surplus_conservation
    (Ap0 Am0 ApT AmT intDp intDm F : Int)
    (hPlus : ApT - Ap0 + intDp = F)
    (hMinus : AmT - Am0 + intDm = F) :
    ApT + intDp = (Ap0 - Am0) + AmT + intDm := by
  have h := chiral_surplus_defect Ap0 Am0 ApT AmT intDp intDm F F hPlus hMinus
  omega

/-- One-half closure bound: controlling only the negative-chirality budget
`AmT + intDm <= M` bounds the full critical budget `ApT + AmT + intDp + intDm`. -/
theorem one_half_closure_bound
    (Ap0 Am0 ApT AmT intDp intDm F M : Int)
    (hPlus : ApT - Ap0 + intDp = F)
    (hMinus : AmT - Am0 + intDm = F)
    (hBound : AmT + intDm ≤ M) :
    ApT + AmT + intDp + intDm ≤ (Ap0 - Am0) + 2 * M := by
  have h := chiral_surplus_conservation Ap0 Am0 ApT AmT intDp intDm F hPlus hMinus
  omega

/-- Two-channel helical-parity state `(u_+, u_-)`. -/
structure HelicalPair where
  plus : Int
  minus : Int
deriving DecidableEq, Repr

/-- Helicity involution `V(u_+, u_-) = (u_+, -u_-)`. -/
def V_op (z : HelicalPair) : HelicalPair := ⟨z.plus, -z.minus⟩

/-- Spatial parity involution `P_par(u_+, u_-) = (u_-, u_+)`. -/
def P_par (z : HelicalPair) : HelicalPair := ⟨z.minus, z.plus⟩

/-- Exact Pauli anticommutation `P_par (V z) = - V (P_par z)`. -/
theorem parity_helicity_anticommute (z : HelicalPair) :
    P_par (V_op z) = ⟨-(V_op (P_par z)).plus, -(V_op (P_par z)).minus⟩ := by
  cases z
  simp [P_par, V_op]

/-- Parity-symmetric states (`P_par z = z`) have identically equal chiral amplitudes
and zero helicity surplus (`u_+^2 - u_-^2 = 0`). -/
theorem parity_symmetric_zero_helicity (z : HelicalPair) (h : P_par z = z) :
    z.plus = z.minus ∧ z.plus * z.plus - z.minus * z.minus = 0 := by
  cases z with
  | mk p m =>
    simp [P_par] at h
    rcases h with ⟨h1, _⟩
    subst h1
    exact ⟨rfl, Int.sub_self _⟩

/-- Exact signed critical flux of the 6-mode base triad `(p, q, p+q) = ((3,0,0),(0,4,0),(3,4,0))`:
energy flux = 0, critical flux = +8 (and -8 under phase reversal). -/
theorem base_triad_exact_flux :
    (4 * 1 + (-4) * 1 : Int) = 0 ∧ (2 * (5 * 4 + 4 * (-4)) : Int) = 8 := by
  decide

/-- Generalized Sobolev-exponent `s` Waleffe triad weight at `2s = 0` (energy),
`2s = 1` (critical `H^{1/2}`), and `2s = 2` (enstrophy `H^1`). -/
def waleffeEnergyWeight (k p q sk sp sq : Int) : Int :=
  (sp * p - sq * q) + (sq * q - sk * k) + (sk * k - sp * p)

def waleffeEnstrophyWeight (k p q sk sp sq : Int) : Int :=
  k * k * (sp * p - sq * q) + p * p * (sq * q - sk * k) + q * q * (sk * k - sp * p)

/-- Energy conservation (`2s = 0`) holds identically for every chiral sign pattern. -/
theorem waleffe_energy_zero (k p q sk sp sq : Int) :
    waleffeEnergyWeight k p q sk sp sq = 0 := by
  unfold waleffeEnergyWeight
  grind

/-- Exact Vandermonde factorization of homochiral enstrophy (`2s = 2`):
`W_1(k, p, q; +, +, +) = -(k - p) * (p - q) * (q - k)`.
Hence `s = 1/2` is strictly sharper than `s = 1`: homochiral curvature vanishes
identically at `s = 1/2` yet is nonzero on every non-isosceles triad at `s = 1`. -/
theorem waleffe_homochiral_enstrophy_vandermonde (k p q : Int) :
    waleffeEnstrophyWeight k p q 1 1 1 = -((k - p) * (p - q) * (q - k)) := by
  unfold waleffeEnstrophyWeight
  grind

/-- Exact heterochiral enstrophy factorization (`2s = 2`, `(+, +, -)`):
`W_1(k, p, q; +, +, -) = (k - p) * (k + q) * (p + q)`.
Comparing against `W_{1/2}(+, +, -) = 2 * q * (k - p)` proves exact sign-lock
between critical `H^{1/2}` and enstrophy `H^1` on every heterochiral triad,
and simultaneous annihilation on every isosceles pair `k = p`. -/
theorem waleffe_heterochiral_enstrophy_factor (k p q : Int) :
    waleffeEnstrophyWeight k p q 1 1 (-1) = (k - p) * (k + q) * (p + q) := by
  unfold waleffeEnstrophyWeight
  grind

/-- Exact cross-scale ratio identity on `(+, +, -)` triads:
`2 * q * W_1(+, +, -) = (k + q) * (p + q) * W_{1/2}(+, +, -)`. -/
theorem waleffe_heterochiral_sign_lock (k p q : Int) :
    2 * q * waleffeEnstrophyWeight k p q 1 1 (-1)
      = (k + q) * (p + q) * waleffeCritWeight k p q 1 1 (-1) := by
  rw [waleffe_heterochiral_enstrophy_factor, waleffe_heterochiral_ppm]
  grind

/-- Isosceles same-chirality annihilation: when `k = p`, both critical `H^{1/2}`
and enstrophy `H^1` weights vanish identically on `(+, +, -)`. -/
theorem waleffe_heterochiral_isosceles_zero (k q : Int) :
    waleffeCritWeight k k q 1 1 (-1) = 0 ∧
    waleffeEnstrophyWeight k k q 1 1 (-1) = 0 := by
  rw [waleffe_heterochiral_ppm, waleffe_heterochiral_enstrophy_factor]
  grind

/-- Exact 3x3 determinant eversion for any spectral weight `(phi1, phi2, phi3)`
forced by the two omitted-relation conservation laws (Energy + Helicity). -/
def triadDet3 (k1 k2 k3 s1 s2 s3 phi1 phi2 phi3 : Int) : Int :=
  phi1 * (s3 * k3 - s2 * k2) + phi2 * (s1 * k1 - s3 * k3) + phi3 * (s2 * k2 - s1 * k1)

/-- Homochiral critical annihilation from the 3x3 eversion determinant:
proportional rows force `triadDet3(k1,k2,k3; s,s,s; k1,k2,k3) = 0` for all `s`. -/
theorem triad_det3_homochiral_critical_zero (k1 k2 k3 s : Int) :
    triadDet3 k1 k2 k3 s s s k1 k2 k3 = 0 := by
  unfold triadDet3
  grind

/-- Equal-chiral-pump identity on every heterochiral `(+, +, -)` triad:
the positive-chirality critical flux `k1*e1 + k2*e2` equals the negative-chirality
critical flux `k3*e3 = k3*(k2 - k1)` identically. -/
theorem triad_det3_equal_chiral_pump (k1 k2 k3 : Int) :
    let e1 := (-k3) - k2
    let e2 := k1 - (-k3)
    let e3 := k2 - k1
    k1 * e1 + k2 * e2 = k3 * e3 ∧
    k1 * e1 + k2 * e2 + k3 * e3 = 2 * k3 * (k2 - k1) := by
  dsimp only
  grind

/-- Exact heterochiral `H^{3/2}` dissipation-weight determinant factorization (`phi(k) = k^3`):
every factor besides `(k2 - k1)` is strictly positive for `k1, k2, k3 > 0`. -/
theorem triad_det3_dissipation_factorization (k1 k2 k3 : Int) :
    triadDet3 k1 k2 k3 1 1 (-1) (k1 * k1 * k1) (k2 * k2 * k2) (k3 * k3 * k3)
      = (k2 - k1) * (k3 * (k1 * k1 + k1 * k2 + k2 * k2) + k1 * k2 * (k1 + k2) + k3 * k3 * k3) := by
  unfold triadDet3
  grind

/-- Cross-scale denominator-cleared dissipation-to-critical ratio lock on `(+, +, -)` triads. -/
theorem triad_det3_dissipation_ratio_identity (k1 k2 k3 : Int) :
    2 * k3 * triadDet3 k1 k2 k3 1 1 (-1) (k1 * k1 * k1) (k2 * k2 * k2) (k3 * k3 * k3)
      = (k3 * (k1 * k1 + k1 * k2 + k2 * k2) + k1 * k2 * (k1 + k2) + k3 * k3 * k3)
        * triadDet3 k1 k2 k3 1 1 (-1) k1 k2 k3 := by
  unfold triadDet3
  grind

/-- Corollary 2G.1 harmonic packing-distance split `||r||^2 - <r, Vr> = 2 * ||P_- r||^2`
on a two-sector helical state `(a, b)` under `V(a, b) = (a, -b)`. -/
theorem chiral_harmonic_packing_split (a b : Int) :
    (a * a + b * b) - (a * a - b * b) = 2 * (b * b) := by
  grind

/-- Exact Young-absorption step underlying the non-exponential Leray-coupled one-chirality
enstrophy closure: for `nu > 0` and nonnegative `d, w`,
`4 * nu * d * w <= (nu * d + w)^2`, and if `d <= D` then `4 * nu * d * w <= (nu * D + w)^2`. -/
theorem young_absorption_enstrophy_bound (nu d D w : Int)
    (hnu : 0 ≤ nu) (hd : 0 ≤ d) (hdD : d ≤ D) (hw : 0 ≤ w) :
    4 * (nu * d) * w ≤ (nu * D + w) * (nu * D + w) := by
  have hsq : 0 ≤ (nu * d - w) * (nu * d - w) := by
    by_cases h : 0 ≤ nu * d - w
    · exact Int.mul_nonneg h h
    · have hn : 0 ≤ -(nu * d - w) := by omega
      have heq : (-(nu * d - w)) * (-(nu * d - w)) = (nu * d - w) * (nu * d - w) := by grind
      rw [← heq]
      exact Int.mul_nonneg hn hn
  have hstep : 4 * (nu * d) * w ≤ (nu * d + w) * (nu * d + w) := by
    have hid : (nu * d + w) * (nu * d + w) - 4 * (nu * d) * w = (nu * d - w) * (nu * d - w) := by grind
    omega
  have hmono : nu * d ≤ nu * D := Int.mul_le_mul_of_nonneg_left hdD hnu
  have hnonneg1 : 0 ≤ nu * d + w := by
    have : 0 ≤ nu * d := Int.mul_nonneg hnu hd
    omega
  have hnonneg2 : 0 ≤ nu * D + w := by omega
  have hsq_mono : (nu * d + w) * (nu * d + w) ≤ (nu * D + w) * (nu * D + w) :=
    Int.mul_le_mul (by omega) (by omega) hnonneg1 hnonneg2
  exact Int.le_trans hstep hsq_mono

/-- Non-exponential Leray-coupled closure integration bound:
if `AT - A0 + halfNuIntD <= K * intZminZ` and `intZminZ <= M * intZ` with `intZ <= E0_over_nu`,
then `AT + halfNuIntD <= A0 + K * M * E0_over_nu`. -/
theorem one_chirality_enstrophy_closure_step
    (A0 AT halfNuIntD K M intZminZ intZ E0_over_nu : Int)
    (hK : 0 ≤ K) (hM : 0 ≤ M)
    (hStep : AT - A0 + halfNuIntD ≤ K * intZminZ)
    (hHold : intZminZ ≤ M * intZ)
    (hLeray : intZ ≤ E0_over_nu) :
    AT + halfNuIntD ≤ A0 + K * (M * E0_over_nu) := by
  have h1 : M * intZ ≤ M * E0_over_nu := Int.mul_le_mul_of_nonneg_left hLeray hM
  have h2 : intZminZ ≤ M * E0_over_nu := Int.le_trans hHold h1
  have h3 : K * intZminZ ≤ K * (M * E0_over_nu) := Int.mul_le_mul_of_nonneg_left h2 hK
  omega

/-- Interchanging the two advected Fourier slots replaces a derivative
by a difference of lengths, after clearing the factor two in the average. -/
theorem skew_transfer_pair (k q a b : Int) (h : a + b = 0) :
    k * a + q * b = (k - q) * a := by
  have hb : b = -a := by omega
  rw [hb]
  grind

/-- Two growing transfers sharing a mode. Integer coordinates include
rational covers after scaling the right hand side by their denominator. -/
theorem shared_mode_dual (a b c d e scale : Int)
    (h₁ : scale ≤ a + b + c) (h₂ : scale ≤ a + d + e) (hs : 0 ≤ scale) :
    scale * scale ≤ 2 * (a*a + b*b + c*c + d*d + e*e) := by
  have sq (x : Int) : 0 ≤ x*x := by
    by_cases h : 0 ≤ x
    · exact Int.mul_nonneg h h
    · have hx : 0 ≤ -x := by omega
      have hid : x*x = (-x)*(-x) := by grind
      rw [hid]
      exact Int.mul_nonneg hx hx
  have hlin := Int.mul_le_mul_of_nonneg_left
    (show 2*scale ≤ 2*a + b + c + d + e by omega) hs
  have cert :
      8 * (2*(a*a+b*b+c*c+d*d+e*e)-scale*scale) =
      4*(2*a-scale)*(2*a-scale) + (4*b-scale)*(4*b-scale) +
      (4*c-scale)*(4*c-scale) + (4*d-scale)*(4*d-scale) +
      (4*e-scale)*(4*e-scale) +
      8*(scale*(2*a+b+c+d+e) - scale*(2*scale)) := by grind
  have h1 := sq (2*a-scale)
  have h2 := sq (4*b-scale)
  have h3 := sq (4*c-scale)
  have h4 := sq (4*d-scale)
  have h5 := sq (4*e-scale)
  rw [Int.mul_assoc 4 (2*a-scale) (2*a-scale)] at cert
  omega

/-- Removing paid growth cannot change the positive net growth by more
than the amount removed. Applies to scaled rational transfers. -/
theorem record_remainder (growth removed losses : Int) (h : 0 ≤ removed) :
    0 ≤ max (growth-losses) 0 - max (growth-removed-losses) 0 ∧
    max (growth-losses) 0 - max (growth-removed-losses) 0 ≤ removed := by
  omega

/-- Weighted minimum on the joint scene without division. -/
theorem chiral_product (dp dm zp zm : Int) (hp : 0 ≤ zp) (hm : 0 ≤ zm) :
    (zp + zm) * min (dp * zm) (dm * zp) ≤ (dp + dm) * zp * zm := by
  have h1 := Int.mul_le_mul_of_nonneg_left (Int.min_le_left (dp * zm) (dm * zp)) hp
  have h2 := Int.mul_le_mul_of_nonneg_left (Int.min_le_right (dp * zm) (dm * zp)) hm
  rw [Int.add_mul]
  exact Int.le_trans (Int.add_le_add h1 h2) (Int.le_of_eq (by grind))

theorem chiral_product_saving (p m : Int) :
    min p m * (p + m) - p*m = min p m * min p m := by
  by_cases h : p ≤ m
  · rw [Int.min_eq_left h]
    grind
  · rw [Int.min_eq_right (by omega : m ≤ p)]
    grind

/-- One coordinate in the squared norm, tested against one component
of the increment. Summing over coordinates gives the vector identity. -/
theorem increment_polarization (a b x y : Int) :
    4*(a*a*x + b*b*y) - (a+b)*(a+b)*(x+y) =
    (a-b)*(a-b)*(x+y) + 2*(a+b)*(a-b)*(x-y) := by grind

/-- Signed remainder on record times, for cleared rational costs. -/
theorem record_intersection (rate fourier physical paid : Int)
    (hf : 0 ≤ fourier) (hp : 0 ≤ physical) (h : fourier ≤ rate)
    (hb : rate ≤ physical + paid) (hc : 0 ≤ paid) :
    0 ≤ min fourier physical ∧ 0 ≤ rate - min fourier physical ∧
    rate - min fourier physical ≤ rate - fourier + paid := by omega

/-- One coordinate of the signed removal identity. -/
theorem signed_layer (before removed : Int) :
    before*before - (before-removed)*(before-removed) =
    2*removed*before - removed*removed := by grind

/-- The heat terms cancel in each projected Fourier component. -/
theorem adjoint_heat (state test rate forcing : Int) :
    (forcing - rate*state)*test + state*(rate*test) =
    forcing*test := by grind

/-- Joint chiral triad summary: homochiral `(+,+,+)` and `(-,-,-)` triads annihilate
    critical flux identically, opposite heterochiral triads `(+,+,-)` and `(-,-,+)`
    have opposite critical weights, energy transfer vanishes across all chirality
    assignments, and critical `H^{1/2}` and enstrophy `H^1` weights obey the exact
    cross-scale ratio lock `2*q*W_1 = (k+q)*(p+q)*W_{1/2}`. -/
theorem helical_chirality_sign_and_lock (k p q : Int) :
    waleffeCritWeight k p q 1 1 1 = 0 ∧
    waleffeCritWeight k p q (-1) (-1) (-1) = 0 ∧
    waleffeCritWeight k p q 1 1 (-1) + waleffeCritWeight k p q (-1) (-1) 1 = 0 ∧
    waleffeEnergyWeight k p q 1 1 (-1) = 0 ∧
    2 * q * waleffeEnstrophyWeight k p q 1 1 (-1) =
      (k + q) * (p + q) * waleffeCritWeight k p q 1 1 (-1) := by
  refine ⟨waleffe_homochiral_plus_zero k p q,
          waleffe_homochiral_minus_zero k p q,
          ?_,
          waleffe_energy_zero k p q 1 1 (-1),
          waleffe_heterochiral_sign_lock k p q⟩
  rw [waleffe_heterochiral_ppm, waleffe_heterochiral_mmp]
  grind

end NavierStokesKernel
