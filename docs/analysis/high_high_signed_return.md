# High/high production: the energy-only obstruction and the signed return

This supplement continues the helical closure in the [manuscript](../../arxiv_submission/NavierStokes_Residual.tex). See also the [cutoff-uniform residual return](trajectory_return.md) for a finite trajectory certificate and an explicit global three-dimensional class. The manuscript's min-enstrophy criterion remains valid. This result tests the stronger packet on an exact PDE trajectory; it is not a regularity proof.

Use normalized measure on the 2π-periodic torus. Write Λ=(-Δ)^(1/2), a=Λu₊, b=Λu₋, q=(a×b)·u, Z=‖Λu‖₂², A=‖Λ^(1/2)u‖₂²/2 and D=‖Λ^(3/2)u‖₂². For a fixed cutoff K, take a_H,b_H above K, keep the full u, let q_HH=(a_H×b_H)·u, and let R_K be the squared L² norm of (q_HH)₊/[max(|a_H|,|b_H|)|u|], set to zero at a zero denominator.

## Proposition: identical kinetic energy, unbounded clipped production

Fix ν>0 and T>0. There are global smooth unforced parity-fixed solutions u_N with E₀=3/4 and ∫₀ᵀ Z≤3/(4ν). For every fixed finite K and all sufficiently large integers N,

    c N² ≤ ∫₀ᵀ R_K Z dt ≤ C N²,
    ∫₀ᵀ |∫ q_HH dx| dt ≤ C/N,

with positive constants independent of N. The lower bound already holds on [0,S/N²] for one fixed S>0. The two readings separate on that same interval. No bound for the clipped integral can depend only on E₀, ν, T and fixed K, even in the parity-fixed scene. This does not exclude a bound for each fixed datum uniform in Galerkin resolution, and it does not disprove the sufficient criterion. In fact A(0)=N in this family.

### Proof

Put X=Nx, Y=Ny, s=N²t, ε=1/N and take u_N=(U(s,Y),0,W_ε(s,X,Y)), with

    U=e^(−νs) sin Y,
    ∂s W_ε + ε U ∂X W_ε = ν(∂X²+∂Y²)W_ε,
    W_ε(0)=sin X−sin 2X.

The field is divergence free; advection has only a vertical component. Substitution gives the full PDE with constant pressure. W_ε solves a global, smooth linear parabolic problem. Inversion (X,Y)↦(−X,−Y) preserves oddness because U is odd and ∂X W is even for odd W. The X-average of W stays zero by the equation. The physical field is therefore parity-fixed and mean-free, with nonzero wavevectors in Nℤ³. There is no low part when N>K. Fourier orthogonality gives E₀=3/4 and A(0)=N; the ordinary energy identity supplies the dissipation bound.

On the base torus v=(U,0,W_ε), the helical definitions give a=(Λv+curl v)/2, b=(Λv−curl v)/2, and hence q=(curl v×Λv)·v/2. At s=0,

    q₀ = ½ sin Y (cos X−2 cos 2X) sin 2X.

In particular, q₀ integrates to zero; at Y=π/2 and (cos X,sin X)=(3/5,4/5) it equals 348/625. At the reflected Y it equals −348/625. Thus clipping in space has already discarded a cancellation before any time integration.

The cutoff also tells us which velocity belongs in the last factor of q_HH. At this same positive witness the physical production is 348N²/625 for K<N. For N≤K<2N only the vertical second harmonic remains above the cutoff. Its curl points along Y and its Λ derivative along Z. Their cross product points along X, where the full velocity still has component sin Y. The resulting production is −2N² cos(2X) sin(2X) sin Y = 336N²/625. Using only the high-frequency velocity in the last factor would give zero throughout this middle band. At K≥2N the high band is empty and the prescribed zero-denominator convention applies. Reflecting Y reverses both nonzero readings.

For completeness, differentiating the scalar equation to order m yields
d‖W_ε‖_(H^m)²/ds + 2ν‖∇W_ε‖_(H^m)² ≤ C_m ε e^(−νs)‖W_ε‖_(H^m)². The leading transport term is skew under integration; each commutator uses a derivative of U bounded by e^(−νs). The zero X-average gives the Poincaré bound with first squared frequency 1. Multiplying by e^(2νs) and integrating gives ‖W_ε‖_(H^m)≤C_m' e^(−νs) uniformly for 0≤ε≤1, in particular at m=5. The equation then bounds ∂s W_ε in H³ uniformly. The maps Λ and curl from H³ to H² and H² into continuous functions in two dimensions give uniform continuity at s=0 for v, Λv and curl v. On one fixed neighborhood of the positive witness and for 0≤s≤S, q is therefore bounded below, while the denominator in ρ is bounded above. Base R is bounded below there after integration, and base Z≥‖∂Y U‖₂²=e^(−2νs)/2. Under pullback R and Z each gain N² and normalized integration is unchanged; dt=ds/N² gives the lower bound. For the upper bound, R≤Z and the uniform exponential bound gives ∫₀^∞ Z(v)²ds<∞ uniformly.

Now let W⁰ be the ε=0 heat solution. Duhamel, the zero X-average and the uniform H⁴ estimate give

    ‖W_ε(s)−W⁰(s)‖_(H³)
      ≤ C ε ∫₀ˢ e^(−ν(s−r)) e^(−2νr) dr
      ≤ C' ε e^(−νs).

The heat comparison v⁰ has U depending only on Y and W⁰ only on X; its triple product integrates to zero at every s by the sine-Y factor. The uniform H³ estimates in the cubic expression give |∫q(v)−∫q(v⁰)|≤C ε e^(−3νs). Under the physical pullback the signed q gains N², which cancels the N⁻² in dt; its absolute spatial mean integrated even to infinite time is O(1/N). This proves both bounds.

## Retain cancellation in space AND time

For any smooth or spectral Galerkin solution let Q_K(t)=∫q_HH dx and J_K(t)=2∫₀ᵗ Q_K(s)ds. The original signed critical energy identity and the exact decomposition a×b=a_L×b+a_H×b_L+a_H×b_H give

    A(t)+ν∫₀ᵗ D = A(0)+J_K(t)+L_K(t),
    sup_(t≤T) |L_K(t)| ≤ 8 C_K E₀ √(T E₀/ν),
    C_K² = Σ_(0<|k|≤K) |k|².

Indeed ‖a_L‖∞,‖b_L‖∞≤C_K‖u‖₂ and the two terms together are bounded instantaneously by 4 C_K‖u‖₂²√Z, including the factor 2 in production. Integrate using the kinetic energy identity. No Sobolev or Young inequality is required for this decomposition.

A one-sided bound on sup J_K is sufficient and necessary for bounded A and ∫D on the smooth branch; a uniform one-sided bound gives the usual critical estimate for Galerkin approximants with uniformly bounded A(0). In the smooth-setting proof, interpolate L∞H^(1/2) with L²H^(3/2) to get L⁴L⁶ and apply Prodi–Serrin. Neither a pointwise bound on Q_K nor a bound on ∫|Q_K| is required. This is a cancellation-preserving reformulation, **not** an independent estimate of J_K for arbitrary data. The proposition neither proves nor refutes such an estimate. The attained chiral product also gives [uniform unweighted half-power integrability of the signed high/high production](trajectory_return.md#unweighted-signed-flux-distribution-and-the-cost-of-a-high-enstrophy-excursion) on every original Galerkin trajectory; this is not an $L^1$ bound on its absolute production.

The general routing lesson is precise here: integration in space, signed accumulation in time, and taking positive parts do not commute. The clipping route can produce divergence on an entirely smooth family precisely where the native signed route becomes small. Retain the signed high/high primitive alongside the clipped diagnostic; do not substitute the latter as an energy-controlled proxy for the former.

## Replay

Run `python3 -B explore/verification/verify_high_high_signed_return.py`. It replays the exact initial three-mode vector calculation, the mean-zero signed read, and cutoff/dilation arithmetic. The linear parabolic estimates above, not the replay, prove the continuum bounds.
