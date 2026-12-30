# Return the trajectory, not just the reading

**Cutoff-uniform helical residual closure across interacting and changing scenes** · 2026-12-19

A measurement can be zero because its terms cancel, or because there was nothing to measure. Those are different scenes. The [signed high/high return](high_high_signed_return.md) supplies an exact fluid example: clipping local production creates a divergent diagnostic on smooth trajectories, while its signed primitive becomes small. The following result closes the actual primitive for certified data, including two explicit fully three-dimensional, interacting, unbounded-energy constructions, the second with an unrestricted number of nonlinear separated packets and amplitude proportional to frequency. It also gives an unconditional late-time bound for every datum, global regular carriers for every smooth datum, unrestricted-amplitude planar nonlinear packets, and total-variation bounds for the original chiral budgets in an evolving enstrophy coordinate.

**Standing:** all statements below are proved under their stated hypotheses; there is no assertion that every arbitrary initial datum passes the finite-time certificate. A general proof of that assertion would establish the unforced periodic existence alternative (B).

## 1. A directly payable residual

Use the manuscript's normalized Haar measure on the 2π-torus, ν>0, mean-free solenoidal fields, Fourier projector P onto divergence-free fields and P_N onto |k|≤N. Write B(f,g)=P(f·∇g), Λ=(-Δ)^(1/2), A=||Λ^(1/2)u||₂²/2, D=||Λ^(3/2)u||₂².

Let v(t) be any C¹ finite Fourier trajectory, supported in |k|≤M over [0,T], not assumed to solve the PDE. Retain the **full** residual before restricting it:

    r = ∂t v + νΛ²v + B(v,v).

In particular a Galerkin trajectory's absent frequencies M<|k|≤2M are part of r; projecting r onto its own admitted space gives a false zero. If v is supplied with a temporal approximation, its temporal residual must enter too.

For N≥M put w=u_N−v and

    e=||Λ^(1/2)w||₂²,  d=||Λ^(3/2)w||₂²,
    F=||Λ^(-1/2)r||₂².

The attained helical factorization gives, without estimating away the relative signs of the two chiral sectors,

    |<Λw,B(w,w)>|
      ≤ 2 C_S³ √e √(d₊d₋)
      ≤ C_S³ √e d,

where C_S is any valid homogeneous H^(1/2)→L³ embedding constant. This applies to every finite cutoff, with the same constant.

### The mixed relation has a signed, computably bounded quadratic form

Write E=Λ^(1/2)w and let S_v be the self-adjoint form whose value is
−Re<Λw,B(v,w)+B(w,v)>. In Fourier coordinates its infinite matrix is banded: k−l must be in the finite support of v. Define

    m(v)=Σ_(p≠0) |p|(1/2+√(1+|p|)) |v_p|.

Then |<E,S_v E>|≤m(v)||E||₂², uniformly in N. Proof:

* Incompressibility makes v·∇ skew-adjoint. Taking the Hermitian part of its critical pairing replaces the factor |k| by (|k|−|l|)/2. Since p=k−l and p·v_p=0, |l·v_p|=|k·v_p|≤min(|k|,|l|)|v_p|. After dividing by √(|k||l|), the absolute coefficient is at most |p||v_p|/2.
* For B(w,v) the coefficient is bounded by |p||v_p|√(|k|/|l|)≤|p||v_p|√(1+|p|), since |l|≥1 and |k|≤|l|+|p|. The Leray projections are contractions and do not change the pairing with divergence-free test fields.
* For each fixed p, Cauchy–Schwarz on the shifted sequence gives Σ_l |E_(l+p)||E_l|≤||E||₂². Summation over the actual p supplies m(v). Zero modes are omitted.

This uses the commutator cancellation before taking the norm; bounding the original advection coefficient would grow with N.

One can improve m(v) without assuming symmetry of the flow. Choose 0≤η<1/2, and any certified scalar γ(t)≥0 such that

    S_v − ηνΛ² ≤ γ(t) I                              (1)

as a quadratic form on the critical normalized coordinates. m(v) is always valid with η=0. Here is a finite, convergent H-packing route for η>0. Split the actual coordinates at radius L, put

    α = λ_max(head of S_v−ηνΛ²),
    β ≥ ||head-to-tail block||,
    τ = m(v)−ην L².

The head is finite. The off-diagonal block has only a finite interface because v is banded; β can be computed there or bounded by m(v). If γ≥max(0,α,τ) and (γ−α)(γ−τ)≥β², then (1) holds, by the two-norm quadratic comparison 2β||E_head||||E_tail||. This is a tested cut, not a privileged decomposition. For fixed v and η>0, as L grows, τ→−∞, β is bounded, and the least signed comparison bound before clipping γ at zero converges to the spectral supremum of S_v−ηνΛ²: α increases to that supremum by density of finite Fourier support in the form domain, and the excess of the larger 2×2 eigenvalue over α is at most β²/(α−τ) once α>τ. Thus recruiting more actual coordinates certifiably resolves the omitted return; it does not assume that omitted blocks vanish.

## 2. The cutoff-uniform trajectory theorem

Set b=ν/(4 C_S³). Use the same reference v for every N≥M, with initial error bound e_init≥||Λ^(1/2)(u₀−v(0))||₂². Let

    G(t)=2∫₀ᵗ γ(s) ds,
    U(t)=exp(G(t)) [ e_init + (2/ν)∫₀ᵗ exp(−G(s)) F(s) ds ].

If U(T)<b², then **for all N≥M, all 0≤t≤T**,

    e_N(t) + ν(1−2η)∫₀ᵗ d_N(s) ds ≤ U(t).               (2)

This is an actual uniform trajectory bound in terms of the attained finite reference, initial residual, full equation residual, and signed mixed form. It can be evaluated with rational/interval enclosures; e.g. exp(G(T)) (e_init+2∫F/ν)<b² is a simpler sufficient test. The test is strict; equality or an uncertified result gives NO CERTIFICATE, not a singularity.

**Proof.** Subtract the equations, retaining P_N r. The w-equation is

    ∂t w+νΛ²w+P_N[B(w,w)+B(v,w)+B(w,v)]=−P_N r.

For √e≤b the helical self term is ≤νd/4; the mixed term is at most ηνd+γe by (1); the full residual term is bounded by √(d F)≤νd/4+F/ν. Thus

    e' + ν(1−2η)d ≤ 2γe + 2F/ν.

Apply the integrating factor exp(−G). Since γ≥0, dropping the factor exp(G(t)−G(s))≥1 on the integrated dissipation gives (2). Initial error for N≥M is ≤e_init by orthogonal projection. A first exit through e=b² contradicts U(t)≤U(T)<b². Hence the estimate holds independently of cutoff. For the finite number N<M the ordinary energy inequality bounds A≤M E₀ and ∫D≤M E₀/ν. This covers every Galerkin cutoff, not just the one used to obtain v.

The exact signed high/high primitive J_K=2∫₀ᵗ∫(Λu_{N,+,H}×Λu_{N,−,H})·u_N follows from the signed balance (not from the clipped surrogate). For every fixed K and N≥M,

    J_K(t) ≤ 2 A(v(t)) + 2ν∫₀ᵗ D(v) ds
             + [2/(1−2η)] U(t) + |L_K(t)|,

where |L_K(t)|≤8 C_K E₀√(t E₀/ν) by the earlier signed return. Indeed A(u_N)≤2A(v)+e, D(u_N)≤2D(v)+2d, drop −A(u_N(0)) in the signed balance. The low contribution in fact obeys a time-uniform improvement: Poincaré gives E(t)≤E₀ e^(−2νt). Integrating the kinetic-energy identity with weight e^(νt) gives ∫₀^∞e^(νt) Z dt≤2E₀/ν; Cauchy–Schwarz yields ∫₀^∞√Z dt≤√(2E₀)/ν. Hence

    |L_K(t)| ≤ 8 C_K E₀ min(√(t E₀/ν), √(2E₀)/ν).      (3)

Equations (2)–(3) close the requested signed primitive on every certified trajectory, including on [0,∞) if U(∞)<b² and the reference has bounded A and integrable D. The original min-dissipation and local overlap criteria remain valid independent routes; they need not pass here. Interpolation gives L∞H^(1/2)∩L²H^(3/2)⊂L⁴L⁶ uniformly. The classical Galerkin compactness and Prodi–Serrin argument yields smooth continuation and uniqueness for smooth data.

### Completeness on the regular branch; a finite, executable certificate

If an actual solution is smooth on [0,T], its finite Fourier truncations converge in sufficiently high Sobolev norms together with their time derivatives. Their m(v) integrals remain bounded and full residual F integrals tend to zero. Therefore for some finite M the strict test passes. One may additionally approximate these finitely many smooth time coefficients and derivatives uniformly by rational polynomial coefficients on finite subintervals (first approximate derivatives, then integrate and approximate the starting values; enforce reality and solenoidality by the rational Fourier projector). This yields a finite rational-polynomial v, a finite convolution for r, and polynomial enclosures on each time interval. Increasing precision of the integrations and bounds recovers a strict positive margin. Conversely a passing finite certificate implies regular continuation. Thus the criterion is complete on the smooth branch, rather than a numerical heuristic which happens to pass some examples. It does not guarantee that a searched certificate exists for every datum.

A usable explicit C_S bound: normalized one-dimensional integration gives |g(x)|≤∫|g|dx_i+2π∫|∂_i g|dx_i for each direction. The three resulting two-coordinate functions satisfy ∫(G₁G₂G₃)^(1/2)≤(∫G₁ ∫G₂ ∫G₃)^(1/2) by iterated Cauchy–Schwarz. Apply this with g=|f|⁴; Hölder gives ||g||₁≤||f||₆³||f||₂ and ||∂_i g||₁≤4||f||₆³||∂_i f||₂. Dividing by ||f||₆³ (zero trivial) yields ||f||₆≤||f||₂+8π||∇f||₂≤(1+8π)||Λf||₂ for mean-free f. The argument also holds for Euclidean-vector f. Interpolation of the analytic family Λ^(−z) between L²→L² and L²→L⁶ (imaginary powers unitary on L²) gives C_S≤√(1+8π)<6. We use the deliberately conservative rational constant 6 below.

## 3. Carry the residual into a *new* trajectory

The full residual is not just a diagnostic. It can be recruited as a forcing to construct the next reference, thereby making (2) pass for larger initial data.

Fix any mean-free solenoidal real trigonometric polynomial W on T³, and a fixed regular, finite Fourier background V(t) solving the unforced PDE, with exponentially decaying Fourier coefficients (e.g. any finite Beltrami eigenfield). The amplitudes of V may be arbitrarily large, but fixed. Let s=N²t, X=Nx, and let

    w₀(s)=exp(−νsΛ²)W,
    (∂s+νΛ²)w₁=−B(w₀,w₀),   w₁(0)=0,
    h_N(t,x)=a_N [ w₀(N²t,Nx)+ε_N w₁(N²t,Nx) ],
    a_N=δ√N,  ε_N=a_N/N,
    v_N=V+h_N.

Here N indexes different initial data, not the Galerkin resolution (call that L'). Both w₀ and w₁ have fixed finite supports and exponential bounds in every Fourier norm: for w₁ use Duhamel and the nonzero frequency heat gap, since B of solenoidal periodic fields has zero mean. This retains the same source interaction in the next equation rather than discarding it as an error.

In physical coordinates the Duhamel correction exactly cancels the entire first nonlinear self residual:

    (∂t+νΛ²)h_N+B(h_N,h_N)
      = a_N³ [B(w₀,w₁)+B(w₁,w₀)+ε_N B(w₁,w₁)](s,X).    (4)

The remaining forcing lives on Nℤ³, with zero mean. Therefore H^(-1/2) costs a factor N^(-1/2); the time L² norm gains N^(-1). The error from (4) is bounded by C δ³(1+ε_N) in L²_t H^(-1/2). The mixed physical residual B(V,h_N)+B(h_N,V) has frequency at least N−M_V≥N/2 when N>2M_V. Its L²_t H^(-1/2) norm is bounded by C δ(1+ε_N): the derivative costs at most N, and the same time and frequency gains apply. Constants depend on V,W,ν, not N. Finally the mixed form reading in section 1 has ∫m(h_N)≤C a_N/√N (1+ε_N)=Cδ(1+ε_N), since spatial coefficient costs at most N^(3/2) and time N^(−2).

Consequently there are δ>0 and a critical perturbation radius r₀>0 depending on V,W,ν but **independent of N**, such that every smooth initial datum

    u₀ = V(0) + δ√N W(Nx) + z₀,   ||Λ^(1/2)z₀||₂≤r₀,  z₀ mean-free and solenoidal,

is globally smooth for all integers N>2M_V. Indeed ∫m(v_N)≤∫m(V)+Cδ, ||r||_(L² H^(-1/2))≤C(δ+δ³) for δ≤1, and e_init≤r₀². Choose δ,r₀ so the simple strict test holds on [0,∞). For each fixed N the reference is smooth and decays, so A(v_N) is bounded and ∫D(v_N) is finite. This proves (2)–(3) uniformly in Galerkin resolution L' and time for each datum. It does not assert a bound on A uniform across the different initial data N (A(0) itself diverges).

This construction is not restricted to parity, one chirality, two dimensions, or a shear. Both kinetic and critical energy can diverge across the family. The exponent √N in a_N is what the carried first nonlinear return permits in this estimate. A plain heat reference leaves a residual of order a_N²/√N in L²_t H^(-1/2), whereas (4) reduces that to order a_N³/N^(3/2). With a_N=δ√N the former is unbounded as N→∞; the latter is bounded by a small δ³. This is a change of the provably admitted data class for the *certificate*, not a novelty claim about all large-data existence results.

### Fully explicit global family, including perturbations

Take ν=1,

    V(t)=e^(−t)(cos z,−sin z,0),
    W=(sin z,sin x,sin y),   C=B(W,W)
      =(sin y cos z,sin z cos x,sin x cos y).

C is solenoidal and nonzero. Each of its modes has squared frequency 2. For w₀=e^(−s)W the forcing is e^(−2s)C. Writing w₁=p(s)e^(−2s)C reduces the forced heat equation to p′=−1 with p(0)=0, so p(s)=−s. Replacing −s by −s+s² keeps the initial field and its derivative, yet leaves a residual 2s e^(−2s)C. The [Fourier calculation](../../explore/verification/verify_trajectory_return.py) checks both residuals on all their modes. W depends on all three spatial coordinates.

Let ||f||_(A_j)=Σ_k |k|^j |f_k|; Euclidean magnitudes may be bounded by component absolute sums. W,C have A₀≤3, A₁≤3 and 6, respectively. A₀(V(t)) and A₁(V(t)) are ≤2e^(−t). The Fourier m bounds are m(W)≤6, m(C)≤15, m(V(t))≤4e^(−t). For 0<δ≤1 and N≥2, ε_N≤1:

    ∫ m(v_N) dt ≤ 4 + 10 δ;
    ||r_self||_(L² H^(-1/2)) ≤ δ³(3+ε_N) ≤4δ³;
    ||r_cross||_(L² H^(-1/2)) ≤20δ.

For the self estimate use ||B(w₀,w₁)+B(w₁,w₀)||₂≤27s e^(−3s) and ||B(w₁,w₁)||₂≤18s² e^(−4s). Their L²_s norms are <3 and <1 respectively, by ∫s^j e^(−λs)=j!/λ^(j+1). For the cross estimate use ||B(V,h_N)+B(h_N,V)||₂≤2a_N N(6 e^(−s)+9ε_N s e^(−2s)); frequencies are ≥N/2; the norm is at most 2√2δ(6/√2+9/√32)<20δ. All estimates may discard exponential factors of V since they are ≤1. Thus for δ=10^(−7), ||Λ^(1/2)z₀||₂≤δ, and C_S=6, the following rational upper bound is strictly below b²:

    3^9 [δ²+2(20δ+4δ³)²] < 1/864².

Indeed 2∫m≤8+20δ<9, e<3. This *explicit* uniform certificate holds for every integer N≥2, all future time, all Galerkin resolutions. The constants are intentionally conservative, not optimized. With z₀=0 the initial kinetic energy is 1/2+3δ² N/4 and A(0)=1/2+3δ² N²/4. Both tend to infinity; data are not required to be parity-fixed or homochiral. The finite checker certifies the arithmetic, supports and exact first nonlinear correction; the continuum proof above is what supplies the estimate.

### Full nonlinear return: arbitrarily many separated packets, at amplitude proportional to frequency

The first correction in (4) pays only the first nonlinear interaction. There is a stronger way to retain the scene: evolve every packet with its **entire** nonlinear equation, then route the cross-packet interactions into the error equation. No spectral restriction on the resulting error is imposed. Unlike the first correction, this route allows amplitude proportional to frequency, arbitrarily many packets, and data whose Fourier-critical norm is itself arbitrarily large.

Use the normalized Fourier norms

    X_j(f) = Σ_(k≠0) |k|^j |f_k|,   j = −1, 0, 1, 2.

The finite-cutoff version of the Lei–Lin Fourier estimate is particularly convenient here. All sums below are over the actual Fourier coefficients, with Euclidean magnitudes and zero mean. Write the Galerkin cutoff as L, to distinguish it from the packet frequencies. Let B_L=P_L B.

**Two exact scene relations.** Incompressibility gives p·f_p=0, so for k=p+q, q·f_p=k·f_p. Orthogonal Leray and Fourier projection give

    X_−1(B_L(f,g)) ≤ X_0(f) X_0(g),                    (5)
    X_0(B_L(f,g)) ≤ X_1(f) X_0(g) + X_0(f) X_1(g).

The factor |k| in (5) cancels the output weight |k|^−1; it is not a derivative assigned to an arbitrary input. Cauchy–Schwarz on the Fourier sum gives X_0(f)^2≤X_−1(f)X_1(f).

For the **signed critical return**, the skewness of solenoidal advection gives

    2 Π(u) = Re Σ_(k=p+l) (|k|−|l|) conj(u_k)·i(l·u_p)u_l.

The identity holds for every cutoff because both u and Λu lie in it. The transverse relation gives |l·u_p|≤min(|k|,|l|)|u_p| and the reverse triangle inequality gives ||k|−|l||≤|p|. Set E_k=√|k| |u_k|. Since min(|k|,|l|)≤√(|k||l|), summing shifted E_k E_l yields

    |Π(u)| ≤ X_1(u) A(u).                               (6)

This estimate of the attained signed flux is valid for either chirality mixture; it does not replace the two chiral completed budgets by unsigned local production. In particular, if a bound K on ∫X_1(u_L) is valid for every cutoff, the critical identity gives

    A(u_L(t)) + ν∫₀ᵗ D(u_L) ≤ A(u₀) exp(K).             (7)

This follows from the integrating factor exp(−∫X_1), with the dissipation weight retained until after integration. Thus the original signed high/high primitive is also bounded, by (7) and (3), and the exact chiral-surplus lock continues to hold. This is a direct critical trajectory bound, not a passage through an enstrophy estimate.

**Full multi-reference return theorem.** For each Galerkin cutoff L, let v_L be any smooth mean-free solenoidal reference in that cutoff. Its restricted equation residual is r_L=∂t v_L+νΛ²v_L+B_L(v_L,v_L). Assume cutoff-independent nonnegative bounds

    ∫₀^∞ X_0(v_L)^2 ≤ B_0,
    ∫₀^∞ X_1(v_L) ≤ B_1,
    ∫₀^∞ X_−1(r_L) ≤ R,
    X_−1(u_L(0)−v_L(0)) ≤ ρ.

Unlike a fixed finite reference in section 2, v_L is allowed to retain more of the exact scene as L grows; the hypotheses must be checked for every L. If

    M = exp(4B_0/ν) (ρ+R) < ν/4,                       (8)

then for all cutoffs and times

    X_−1(u_L−v_L)(t) + (ν/2)∫₀ᵗ X_1(u_L−v_L) ≤ M,
    A(u_L(t)) + ν∫₀ᵗ D(u_L) ≤ A(u₀) exp(B_1+2M/ν).    (9)

Proof: subtract the exact cutoff equations, writing w=u_L−v_L, x=X_−1(w), y=X_1(w), b=X_0(v_L). Differentiating finite Fourier magnitudes gives the upper derivative inequality (at a zero coefficient use the upper right derivative)

    x' + νy ≤ xy + 2b√(xy) + X_−1(r_L).

Up to x=ν/4 the self term costs at most νy/4. Young pays the mixed term by νy/4+4b²x/ν. Integration gives the first inequality (9), excluding the first exit by (8). Then ∫X_1(u_L)≤B_1+2M/ν and (6) proves the second. The usual Galerkin limit and critical continuation give global smoothness for smooth data. The same argument on [0,T] uses only the corresponding restricted integrals; taking T=T₀ from section 4 is sufficient for global closure. This is a sufficient criterion, not a universal estimate of B_0,B_1,R.

**Exact nonlinear fast packets.** If h_L is an exact Galerkin solution with X_−1(h_L(0))≤a<ν, (5) gives

    X_−1(h_L(t)) + (ν−a)∫₀ᵗ X_1(h_L) ≤ a,
    ∫₀^∞ X_0(h_L)^2 ≤ a²/(ν−a),
    sup_t X_0(h_L(t)) ≤ X_0(h_L(0)) exp(2a/(ν−a)).

The first bound follows from the differential inequality x'+(ν−x)y≤0; use a strict intermediate threshold a'<ν and then x(t)≤a by monotonicity on the interval. The third bound follows from the second inequality in (5), the nonnegative X_2 dissipation and Gronwall. If the initial support lies in Nℤ³, the same is true at all times, by convolution closure and uniqueness of the finite-dimensional ODE. Hence

    ∫₀^∞ X_0(h_L) ≤ a/[N(ν−a)].

This last relation is a true time-integrated gain from the actual scene. The isolated packet can produce all its nonlinear harmonics, even outside its initial shell.

Take an arbitrary finite number m of such packets, with radii N_1<...<N_m, and let v_L=Σ_j h_{j,L}. They may share lattice sites once evolved; orthogonality is not assumed. Define a_j<ν as their initial X_−1 bounds and b_j=X_0(h_j(0)) exp(2a_j/(ν−a_j)). The full residual of their sum is precisely the sum of ALL ordered cross interactions, not the sum of their self terms:

    r_L = Σ_(i≠j) B_L(h_{i,L},h_{j,L}).

Thus the following cutoff-independent values suffice in (8):

    R = 2 Σ_(i<j) b_i a_j/[N_j(ν−a_j)],
    B_0 = Σ_j a_j²/(ν−a_j) + R,
    B_1 = Σ_j a_j/(ν−a_j).                              (10)

No restriction on the number of participating packets occurs. The initial residual z₀ is unrestricted in Fourier shape and chirality, subject only to X_−1(z₀)≤ρ.

**Explicit globally closed family at every viscosity.** Let m≥1, choose an integer Q≥1+m 2^(m+6), N_j=Q^(j−1) N_* with any integer N_*≥1, and take any smooth mean-free solenoidal z₀ with X_−1(z₀)≤ν 2^(−m−5). Then

    u₀(x) = (ν/24) Σ_(j=1)^m N_j W(N_j x) + z₀,
    W=(sin z,sin x,sin y),

has a global smooth solution, and for every spectral cutoff L and time t,

    A(u_L(t)) + ν∫₀ᵗ D(u_L)
      ≤ A(u₀) exp(m/7+1/8).                             (11)

Here both m and the base dilation N_* are unrestricted; the bound depends on the datum, but not on its Galerkin resolution or on time. In particular the multiplicative amplification is independent of N_* and Q.

To verify the strict budget, each packet has a_j=ν/8 and initial X_0=νN_j/8. Since exp(2/7)<2, b_j≤νN_j/4, B_1=m/7, and

    R ≤ (ν/14) Σ_(i<j) N_i/N_j ≤ ν m/[14(Q−1)],
    B_0 ≤ ν m/56 + R.

The geometric sum gives R/ν≤1/[14·2^(m+6)], so 4B_0/ν≤m/14+4R/ν<m/2. Since exp(1/2)<2, (8) yields

    M/ν < 2^m (2^(−m−5)+1/[14·2^(m+6)])
         = 1/32+1/896 = 29/896 < 1/16 < 1/4.

Equation (9) is therefore stronger than (11). The inequalities exp(2/7)<2 and exp(1/2)<2 follow by comparison of their exponential series with the geometric series. The finite arithmetic replay tests these bounds with exact fractions.

With z₀=0 the initial Fourier support of distinct packets is disjoint, so

    X_−1(u₀)=mν/8,
    E₀=(ν²/768)Σ_j N_j²,
    A(0)=(ν²/768)Σ_j N_j³.

In particular this is not merely the globally small Fourier-critical data of a single packet dilated repeatedly: X_−1(u₀) exceeds any prescribed value when m increases, while the full self and cross nonlinear equations are retained. Each W has the same nonzero fully 3D interaction C exhibited above, and distinct packets also have nonzero mixed interactions (for example, the pair of modes at (0,0,N_i) and (N_j,0,0) sends a nonzero transverse e_y component to their sum). No one-chirality, shear, parity restriction on z₀, or finite-triad evolution assumption is required.

**An arbitrary-size fixed exact background.** A further packet can be a finite Beltrami eigenfield V₀, with curl V₀=±μV₀, not restricted by X_−1 smallness. Its exact cutoff solution is either zero or exp(−νμ²t)V₀ on every cutoff, since all its frequencies have radius μ and B(V,V)=0. Put b=X_0(V₀). In (10) add b²/(2νμ²) to B_0, b/(νμ) to B_1, and add the cross budget 2b Σ_j a_j/[N_j(ν−a_j)] to both R and B_0. For any fixed b, μ, and m, first choose Q large, then choose N_* large: both cross budgets tend to zero, while B_0 remains bounded independently of N_*. Choose a positive ρ small enough that (8) closes. This is a fixed critical Fourier-norm neighborhood, independent of N_*, around fully nonlinear packets plus a background of arbitrary fixed magnitude. The background is retained as its exact scene, not treated as a small perturbation.

**Comparison with the single-packet closure (Section 2).** Amplitude grows as N rather than √N, and the reference retains arbitrary numbers of simultaneously interacting packets. The cross-return is paid by scale separation, not by denying the higher relations. The Fourier bound (5) is the torus counterpart of Lei–Lin's established small-data method ([CPAM 64 (2011), 1297–1304](https://doi.org/10.1002/cpa.20361)); large-data superposition and nonlinear smallness also have substantial precedent in Chemin–Gallagher ([2006](https://arxiv.org/abs/math/0508374), [2009](https://www.sciencedirect.com/science/article/pii/S0294144908000140)). The contribution here is the explicit multi-cutoff return (8)–(11) into the signed helical balance, including the prefactor independent of the dilation, not a claim of priority for these methods. For arbitrary data, a partition into such sufficiently separated and individually controlled packets has not been shown to exist. Merging all packets into a single block with uncontrolled X_−1 would merely reintroduce the original arbitrary-data problem.

## 4. Unconditional late-time closure, for every initial datum

Let E₀>0 and pick a time S≥0 and length ℓ>0 with

    q = E₀ exp(−2νS)/(νℓ) < ν²/C_S⁶.

For every Galerkin cutoff, the energy identity on [S,S+ℓ] forces some t_N in that interval with ||Λ^(1/2)u_N(t_N)||₂²≤Z_N(t_N)≤q. The unforced helical estimate from section 1 with v=0 gives e'/2+(ν−C_S³√e)d≤0. A first-exit argument keeps e≤q, hence for the common deterministic time T₀=S+ℓ,

    sup_(N,t≥T₀) ||Λ^(1/2)u_N(t)||₂² ≤ q,
    sup_N ∫_(T₀)^∞ D_N ≤ q/[2(ν−C_S³√q)].

For E₀=0 the field vanishes. Thus the early interval is the only interval requiring an additional trajectory certificate, and one can select it from the kinetic energy and viscosity before evolving anything. A successful finite certificate through T₀ gives global regularity; no new high-frequency condition needs to be imposed after T₀. Eventual regularity itself is classical; this records the quantitative cutoff-uniform consequence within the attained helical relations.

### Helicity zero is not a parity predicate

For any distinct positive integers m_j and signs s_j=±1 the fields
b_j=(cos(m_j z),−s_j sin(m_j z),0) are curl eigenvectors s_j m_j b_j. Their arbitrary heat sum has zero advection, and H(t)=Σ c_j exp(−2νm_j²t), where c_j=s_j m_j a_j²/2. For m=1,4 and signed amplitudes (a,s)=(2,+1),(1,−1), H(0)=0 but H(t)=2(exp(−2νt)−exp(−32νt))>0 for t>0; the completed budgets remain equal to 2. Conversely u=e^(−νt)(cos z,0,0) has H identically zero but is not fixed by the origin-centered parity map.

More generally choose c_j=1/∏_(i≠j)(m_j²−m_i²), a_j=√(2|c_j|/m_j), s_j=sign(c_j). Lagrange interpolation of x^r shows Σ c_j m_j^(2r)=0 for 0≤r<n−1 and equals 1 for r=n−1. Thus arbitrarily many initial derivatives of H vanish, although H^(n−1)(0)=(−2ν)^(n−1) is nonzero. The full heat jet of length n determines the n signed coefficients by Vandermonde inversion on the declared n-shell scene, not on arbitrary nonlinear trajectories. This is an exact unrestricted-source H-packing manifestation; it does not promote instantaneous zero helicity to parity symmetry.

### Discern the occupied shells without equally spaced observations

In the same exact, unforced, zero-advection shear scene, permit both curl signs on any finite collection of distinct positive axial frequencies $m_j$. Let $e_{j,+},e_{j,-}\ge0$ be their kinetic energies at time zero. Orthogonality of the two curl signs and of distinct frequencies gives the simultaneous laws

$$E(t)=\sum_j e_j e^{-2\nu m_j^2t},\qquad
 H(t)=\sum_j h_j e^{-2\nu m_j^2t},\quad
 e_j=e_{j,+}+e_{j,-},\quad h_j=m_j(e_{j,+}-e_{j,-}).$$

For $n$ known frequencies, arbitrary $n$ distinct nonnegative time readings of each of $E$ and $H$ determine all $e_j,h_j$. The evaluation matrix of the distinct exponentials is nonsingular: if a nonzero combination of $n$ distinct exponentials has $n$ distinct zeros, multiply by one inverse exponential and differentiate. This removes a term and leaves a combination with $n-1$ distinct zeros by Rolle, impossible by induction from a nonzero single exponential. For an *unknown* support with at most $n$ occupied frequencies, $2n$ distinct readings of $E$ identify the occupied support and energies if such an actual realization exists: subtract any competing supports and apply the same argument to their union. Since $e_j>0$ at occupied shells, no shell disappears through cancellation of chiral signs. On that support the $H$ readings discern each signed energy surplus. Recover the individual chiral energies as $(e_j\pm h_j/m_j)/2$; simultaneous feasibility requires both to be nonnegative (and at least one positive for occupied shells). Conversely any such energies give a genuine shear by taking the amplitudes $\sqrt{2e_{j,\pm}}$ in the displayed curl eigenfields. The phases within those sectors are not determined by these observations.

This is a whole-data inverse result for arbitrary-amplitude shear solutions, not a perturbative or single-frequency approximation. A spectrum with balanced nonzero chiral energies can be absent from *every* signed $H$ reading and still be measured by $E$. Equally spaced samples and derivatives at an initial time are not required. Exact uniqueness does not furnish uniform robustness for late or indistinguishably close sample values. General nonlinear Navier–Stokes joins Fourier modes and need not obey these finite exponential laws; the result does not remove the arbitrary-data early-time obligation. Compare the [irregular mixture separation](https://github.com/TheCosmicPattern/axioms/blob/main/axioms/residual_closure.md#which-finite-mixtures-can-irregular-observations-discern).

### Which actual Fourier phases admit one reflection?

The all-time energy and helicity readings of the shear above determine the occupied chiral energies but need not determine any reflection centre. The following identity applies at every instant to **every** real, mean-zero, finite solenoidal Fourier field, including an arbitrary Galerkin trajectory. Use normalized torus measure; choose one index from each nonzero conjugate frequency orbit and write $z_k=\widehat u(k)=c_{k,+}h_{k,+}+c_{k,-}h_{k,-}$ in an orthonormal curl basis with $h_{k,-}=\overline{h_{k,+}}$. Thus $z_k\cdot z_k=2c_{k,+}c_{k,-}$, where the dot is bilinear. Put $w_k=|k|^3|z_k\cdot z_k|$, and for $w_k>0$ write $\zeta_k=\overline{z_k\cdot z_k}/|z_k\cdot z_k|$. The coefficient of $u(2a-x)$ is $e^{-2ik\cdot a}\overline{z_k}$. Parseval consequently gives the exact relation
$$
D(v_a)=\sum_k |k|^3(|c_{k,+}|-|c_{k,-}|)^2+
\frac12\sum_{w_k>0}w_k|e^{2ik\cdot a}-\zeta_k|^2. \tag{R}
$$

The first term is independent of $a$. The second vanishes for an actual common centre **if and only if**
$$\prod_{w_k>0}\zeta_k^{m_k}=1\quad\text{whenever }m_k\in\mathbb Z,\ \sum_{w_k>0}m_k k=0.$$
Necessity follows by substituting the common centre. Conversely the condition defines a unit-circle character on the integer lattice generated by the actual occupied frequencies with $w_k>0$. Choose an integer basis of that lattice (rank at most three); its vectors are linearly independent over $\mathbb R$. Solve $2k_i\cdot a=\arg\chi(k_i)$ on those basis vectors. The resulting $a$ realizes the character on every generator. No condition is imposed by a zero $w_k$; its contribution to the first term remains. The Fourier orientation used for the calculation does not alter either the identity or its compatibility criterion.

Each actual phase relation also supplies an explicit lower bound on the excess in (R):
$$\inf_a\frac12\sum_k w_k|e^{2ik\cdot a}-\zeta_k|^2\ \ge\
\frac{|1-\prod_k\zeta_k^{m_k}|^2}{2\sum_k m_k^2/w_k}$$
for every nonzero integer relation supported where $w_k>0$. Indeed the absolute difference of a product of unit complex factors is bounded by the sum of their absolute differences, with multiplication by an integer exponent costing at most its absolute value. Apply Cauchy–Schwarz with weights $w_k$. This is a quantitative version of a jointly inconsistent closed relation, comparable to [the residue constraints in the robotics letter](https://github.com/TheCosmicPattern/notes/blob/main/notes/E3_SLAM_HOLONOMY_BRIEF.md#when-a-loop-constrains-a-residue).

**An exact nonlinear-solution witness.** On the zero-advection shear scene take $u=(2\cos z-2\sin 2z,0,0)$ and the alternative $\tilde u=(2\cos z+2\cos 2z,0,0)$. Both evolve by heat, have identical energy and helicity at every time, and equal chiral dissipation at every time. At time zero their coefficients at positive frequencies 1 and 2 are respectively $(1,i)$ and $(1,1)$ along the first coordinate. For $\tilde u$ reflection about the origin costs zero. For $u$, writing $x=\cos(2a_z)$, (R) gives $D(v_a)=1-x+16x^2$, whose attained least value is $63/64$ at $x=1/32$. At time $t$ the expression becomes $A(1-x)+2Bx^2$ with $A=e^{-2\nu t}$ and $B=8e^{-8\nu t}$: the least cost is $A-A^2/(8B)$ if $A\le4B$ and $2B$ otherwise. It is strictly positive at every finite time. Both fields are smooth for all time. Thus the nonzero phase excess discerns compatibility, not singularity. [The exact replay](../../explore/verification/verify_trajectory_return.py) checks the coefficient identity and the attained two-shell minimum. Formula (R) evaluates the reflected entry of the [original-data signed transfer cover](../../OPEN_STATEMENTS.md) on its actual phase scene, rather than inferring that entry from chiral energies.

**Which centres attain it?** Put $p=e^{2ia_z}$ and $x=\Re p$. Completing the square gives

$$A(1-x)+2Bx^2=A-\frac{A^2}{8B}+2B\left(x-\frac{A}{4B}\right)^2.$$

Thus $x_*=\min(1,A/(4B))$. Before $t_*=\log(32)/(6\nu)$ two phases $p=x_*\pm i\sqrt{1-x_*^2}$ minimize the cost. They meet at $1$ and stay there. This determines the last coordinate of a centre modulo $\pi$ for each phase and leaves the two transverse coordinates free. At time zero the lower bound from the relation $(2,-1)$ is $16/33$. The exact minimum $63/64$ requires imaginary part $\pm\sqrt{1023}/32$. No phase with both coordinates rational attains it. Rational phases approach it along the unit circle.

A rational calculation can certify the minimum without supplying a rational optimizer. In the [two-path rotation comparison](https://github.com/TheCosmicPattern/notes/blob/f3786728803c8cddb3ef20624138751041f6b829/tex/E3_Cographic_Holonomy_SLAM_Letter.tex#L107-L129), both paths contribute to the linear term. Match the two coefficients separately:

$$\frac A{16}\,8\bigl(wx^2+2(1-x)\bigr)=A(1-x)+2Bx^2\quad\text{when }w=4B/A.$$

The rotation problem uses $0\le x\le1$. Negative $x$ cannot minimize the shear cost since changing its sign lowers the linear term. At time zero the shared weight is 32. The rotation cost $63/4$ returns $63/64$ after scaling. Counting only one path when choosing the weight would give 16 and return $31/32$. The two signs of the minimizing phase transfer while distinct. The free transverse coordinates and the evolution equation belong to the fluid problem.

### Let the energy readings discern how many shells are occupied

The same shear permits countably many shells with summable nonnegative energies. Write $E(t)=\sum_j e_j e^{-\lambda_j t}$, where $\lambda_j=2\nu m_j^2$ and only genuinely occupied shells have $e_j>0$. At any $n$ distinct nonnegative times $t_i$, form the simultaneous readings $G_{ij}=E(t_i+t_j)$. Then

$$G=\sum_j e_j v_jv_j^*,\qquad (v_j)_i=e^{-\lambda_j t_i},\qquad \mathrm{rank}\, G=\min(n,\#\{j:e_j>0\}).$$

The sums converge since $e_j$ are summable. For any vector $a$, $a^*Ga=\sum_j e_j|v_j^*a|^2$ vanishes precisely when it is orthogonal to every occupied vector. Any $k\le n$ vectors at distinct frequencies are independent by the preceding Rolle argument restricted to $k$ observation times. Thus rank less than $n$ determines the **entire** finite support size, without assuming a support bound in advance; full rank certifies at least $n$ occupied shells, including the possibility of infinitely many.

If the observed rank is $m<n$, the set of sum times contains at least $2n-1$ distinct elements: order the times and take $t_1+t_i$ for all $i$, then $t_n+t_i$ for $i\ge2$. This supplies the $2m$ exact energy observations required by the preceding support uniqueness argument. The $n$ original helicity observations then determine all signed shell coefficients. Balanced helicity alone may vanish identically even when every shell is occupied. Rank here is an exact reading of a positive Gram scene, not a numerically stable rank certificate or a substitute for the nonlinear equation; compare [partially read Gram contacts](https://github.com/TheCosmicPattern/yang-mills/blob/main/SCENE.md#when-the-omitted-contacts-are-unread-rather-than-zero).

### When irregular energy readings exclude all other shells

The sum-time Gram calculation is not required when arbitrary exact energy observations match a finite occupied scene. Suppose $E(t_i)$ at $2m+1$ arbitrary distinct nonnegative times match a positive $m$-shell energy law. The [positive observation theorem](https://github.com/TheCosmicPattern/axioms/blob/main/axioms/residual_closure.md#when-finitely-many-readings-exclude-every-additional-positive-participant) excludes every other positive measure, including infinitely many occupied shells. In this native scene construct $F(\lambda)=\sum_i c_i e^{-\lambda t_i}$ to vanish doubly at the candidate's $\lambda=2\nu k^2$. The multiplicity-aware Rolle bound guarantees it is strictly positive at every other frequency after choosing its sign. The observed $\sum_i c_i E(t_i)=0$ then forces each omitted positive energy to vanish. The actual helicity samples at $m$ distinct times give the signed surpluses on that entire occupied support, and the previously attained nonnegative reconstruction gives each chiral energy. No sum-time grid, competing support bound or time derivative observations were supplied.

This count is sharp for uniform identification among positive shear spectra at arbitrary observation times: for any $2m$ distinct times choose $2m+1$ distinct allowed axial frequencies. The cofactor null vector of their exponential evaluation matrix has alternating signs, providing genuine positive shear energies on $m$ and $m+1$ shells with exactly the same observations. Choosing equal energies in the two curl signs of each occupied shell makes every helicity reading zero in both cases. Even the complete signed $H$ history then leaves the two scenes indistinguishable at the supplied energy samples. This is a native failing twin, not a hypothetical signed energy trajectory.

For a one-shell example, put energy 255 on frequency 2. A second shear puts energies 31 and 224 on frequencies 1 and 3. Split each energy equally between its two curl signs. Both helicities vanish throughout. At time zero both energies total 255. At the time $t$ with $e^{-2\nu t}=1/2$, the three decay factors are $256,32,1$ in units of $1/512$, and $31\cdot256+224=255\cdot32$. Repeating either observation leaves both spectra possible. At $2t$, the quantity $E(0)E(2t)-E(t)^2$ is zero for the single shell and $31\cdot224(1/2-1/512)^2$ for the other. This particular third observation measures the spread of the two decay factors directly.

The certificate concerns exact unforced shear solutions of unrestricted amplitude, not arbitrary interacting Fourier data. The finite candidate must actually match; no finite support size is inferred from a nonsingular record alone.

## 5. Multiplicity of scenes: return without a small-amplitude assumption

The same relations (5)–(9) lead to three distinct closures. In the first, each participating scene is allowed arbitrary amplitude and its own nonlinear dynamics. In the second, *every* smooth datum has a lossless regular carrier. In the third, nothing about the original datum is changed: the evolving enstrophy determines the weight under which the signed return has finite total variation. The three statements have different domains; their distinction is part of the result.

### Arbitrary-amplitude nonlinear scenes in different planes

For finitely many nonzero integer vectors n_j, let Γ_j={k∈ℤ³:k·n_j=0}. In each plane choose any smooth real mean-free solenoidal profile W_j supported on Γ_j. No individual smallness condition is required. The profiles may have three velocity components and different planes.

Here is the isolated reference estimate, including its cutoff-uniform constants. Write n̂=n/|n|, W=h+θ n̂, with h tangent to the plane. The Galerkin evolution w_M retains Γ by convolution, Leray projection and uniqueness. On Γ, n̂·∇=0, so its advection is by h; the tangent vorticity ζ=n̂·curl h satisfies the projected scalar advection-diffusion equation. The cutoff commutes with the scalar curl, and testing with ζ cancels advection. Thus, writing Z_h=||Λh||₂² and Y_h=||Λ²h||₂²,

    Z_h' + 2νY_h = 0,    ∫Y_h ≤ Z_h(0)/(2ν).

Set S=Σ_(k∈Γ\{0})|k|⁻⁴<∞ (a rank-two lattice). Fourier Cauchy–Schwarz gives ||h||∞≤√S ||Λ²h||₂. For any mean-free vector or tensor g on Γ, Parseval and discrete Young give ||g||₄≤||ĝ||_(ℓ^(4/3))≤S^(1/4)||Λg||₂ (apply the convolution inequality to |g|², using Euclidean coefficient magnitudes). Consequently

    ||Λ(h·∇w_M)||₂
        ≤ ||h||∞ ||Λ²w_M||₂ + ||∇h||₄ ||∇w_M||₄
        ≤ 2√S √Y_h √Y_w,

where Y_w=||Λ²w_M||₂². Test the equation with Λ⁴w_M; put Y₃=||Λ³w_M||₂² and use Young:

    Y_w' + νY₃ ≤ (4S/ν)Y_h Y_w,   Y₃≥Y_w.

The integrating factor exp(νs/2−(4S/ν)∫₀ˢY_h) therefore yields, for every M and s,

    e^(νs/2) Y_w(s) + (ν/2)∫₀ˢ e^(νr/2)Y₃(r)dr ≤ H,
    H = ||Λ²W||₂² exp(2S ||Λh(0)||₂²/ν²).

The factor exp(−(4S/ν)∫Y_h) retained on the left after integration is bounded below by its value at s; projected initial norms are no larger than full ones. Write b=√(S H). Cauchy–Schwarz on Fourier coefficients and then in time gives

    X₀(w_M(s)) ≤ b e^(−νs/4),
    ∫X₀ ≤ 4b/ν,    ∫X₀² ≤ 2b²/ν,    ∫X₁ ≤ 2b/ν.

For the last estimate use X₁≤√S√Y₃ and the integrable reciprocal time weight. This is a full nonlinear estimate, including the normal passive component.

Now let h_(j,L)=N_j w_(j,L/N_j)(N_j²t,N_j x), with distinct positive integer dilations N_j in increasing order. Here a real cutoff radius means include exactly the lattice points in its ball. Each profile is an exact projected trajectory at cutoff L: its native Fourier lattice is invariant, and both the equation and cutoff scale exactly. Keep all ordered cross interactions in the residual of their sum. Equation (5) and the preceding estimates give

    R ≤ (8/ν)Σ_(i<j) b_i b_j N_i/N_j,
    B₀ ≤ β+R,    β=(2/ν)Σ_j b_j²,
    B₁ ≤ (2/ν)Σ_j b_j.

The bounds use the supremum for the slower reference and the time integral for the faster one, not orthogonality. Choose

    r_*=(ν/16) exp(−4(β+ν)/ν),
    Q>max(1, 4(Σ_j b_j)²/(ν r_*)),
    N_(j+1)≥Q N_j,    X_−1(z₀)≤r_*.

Then R<r_* (or R=0 for zero cross budget), B₀≤β+ν and M≤ν/8 in (8). For the actual coupled solution from

    u₀(x)=Σ_j N_j W_j(N_j x)+z₀(x)

we obtain for every Galerkin cutoff L and time t

    A(u_L(t))+ν∫₀ᵗD(u_L) ≤ A(u₀) exp(2Σ_j b_j/ν+1/4).      (12)

The same continuation as (9) gives global regularity for smooth z₀. The multiplier is independent of all dilations and the cutoff. The datum need not possess *any* common plane of symmetry: e.g. take W₁=(sin y,sin 2x,0), W₂=(0,sin z,sin 2y), W₃=(sin 2z,0,sin x) with independent nonzero amplitudes. Each planar self interaction has nonzero projected vorticity transport and the aggregate has Fourier directions spanning ℤ³. Cross interactions are nonzero and are not suppressed in (12). The theorem also includes nonzero normal components. Prior large-data results use two-dimensional profiles and separated scales; the specific return here is (12) with explicit plane-dependent constants and every cross-cutoff interaction accounted for.

### Every datum has a lossless regular carrier

A different scene recruits every Fourier direction of arbitrary smooth real mean-free solenoidal u₀, rather than starting with separately small packets. Let X=X_−1(u₀). If X=0 the datum vanishes. Otherwise put

    β=X²/(2ν),    r_*=(ν/16)exp(−4(β+ν)/ν).

Select a finite head of complete conjugate pairs {±k_j} such that the X_−1 norm of the tail is at most r_*. Set a_j=2|û₀(k_j)|/|k_j|, so Σ a_j≤X. Every individual pair is an exact heat solution of the projected nonlinear equation: its velocities are transverse to k_j, so each ordered interaction within that pair is zero.

Choose integer N_j≥2, all destination pairs {±N_j k_j} distinct and outside the selected head. Require r_(j+1)≥Q r_j for r_j=|N_j k_j|, where Q>max(1,X²/(ν r_*)). There are arbitrarily large integers available at every choice. Define the finite **swap of normalized coefficient pairs** T:

    (Tu₀)̂(N_j k_j) = N_j û₀(k_j),
    (Tu₀)̂(k_j)    = û₀(N_j k_j)/N_j,

and the conjugates at the negative frequencies. Leave every other pair unchanged. T is an involution for the chosen swaps; it retains reality, transversality, smoothness and exactly X_-1(u₀). Even a nonzero coefficient formerly at a destination is retained. In particular this is not a projection, truncation or deletion of data.

At the destination, the transported head decomposes into exact heat pairs H_j. The transported tail z₀ has X_−1(z₀)≤r_*; there are no hidden assumptions about its other modes. At cutoff L each pair is either present in full or absent. For the present pairs,

    X₀(H_j(t)) = a_j r_j e^(−νr_j²t),
    ∫X₀(H_j)² = a_j²/(2ν),    ∫X₁(H_j) = a_j/ν,
    ∫X₀(H_i)X₀(H_j) = a_i a_j r_i r_j/[ν(r_i²+r_j²)]
                     ≤ a_i a_j/(νQ)       (i<j).

Their sum is the reference, not assumed to solve the full equation. The entire ordered cross residual is bounded by R≤X²/(νQ)<r_*, B₀≤β+R, B₁≤X/ν. Equation (8) now gives M≤ν/8, hence

    A((Tu₀)_L(t))+ν∫₀ᵗ D((Tu₀)_L) ≤ A(Tu₀) exp(X/ν+1/4)     (13)

for every cutoff and time; (Tu₀)_L denotes the *solution* with initial P_LTu₀. This supplies a regular carrier of every smooth datum with a multiplicative bound depending only on its original critical Fourier norm and viscosity, not on the number of swaps or destination radii. Arbitrarily different directions and arbitrarily large individual amplitudes are allowed.

**What happens to the evolution under the swap?** The swap preserves the normalized initial coefficients. A mode moved from k to Nk has heat decay rate νN²|k|². Different dilation factors can therefore require different time changes. Moving two modes independently can also change which mode receives their nonlinear interaction. Pulling the carrier equation back by T gives the operators T⁻¹Λ²T and T⁻¹B(T·,T·). The estimate (13) applies to the carrier; regularity of the original flow remains open.

A common integer dilation N scales the cutoff by N and time by N². For v(t,x)=a u(N²t,Nx) at fixed viscosity, the time derivative and viscous term scale by aN², while advection scales by a²N. For a solution u the resulting equation residual is aN(a−N) times its original projected advection at the scaled arguments. Taking a=N preserves the equation and the normalized Fourier amplitude |û(k)|/|k|. The velocity amplitude itself grows by N. Holding velocity amplitude fixed at a=1 changes the equation whenever N>1 and the projected advection is nonzero.

## 6. An all-data signed trajectory bound on the original scene

The data need not be changed to obtain a global bound on a different, explicitly stated trajectory reading. Retain the enstrophy as an evolving coordinate, not a fixed normalization. All estimates here hold for the original unforced Galerkin solution, all cutoffs and all t≥0.

Write E=||u||₂²/2, Z=||Λu||₂², Y=||Λ²u||₂², and let E₀ denote full initial kinetic energy. Put L₀=E₀/ν. The kinetic balance and spectral gap give

    E' = −νZ,  E≤E₀e^(−2νt),  ∫Z≤L₀,  ∫e^(νt)Z≤2L₀.

All unmarked integrals below are over [0,∞); estimates on finite intervals follow by nonnegativity. Let C₆ and C_S be valid homogeneous Sobolev constants H¹→L⁶ and H^(1/2)→L³ from section 2. With K=C₆ C_S, testing against Λ²u and interpolating gives

    Z'/2 + νY ≤ ||u||₆ ||∇u||₃ √Y ≤ K Z^(3/4)Y^(3/4).
    Z' + νY ≤ c Z³,  c=2K⁴/ν³.

Indeed maximizing K Z^(3/4)Y^(3/4)−νY/2 over Y≥0 gives 27K⁴ Z³/(32ν³), which suffices. For any fixed a>0 (in enstrophy units), set

    B_*=(cL₀+1/a)/ν,    V_*=2cL₀+1/a.

Divide the differential inequality by (a+Z)². Since Z³/(a+Z)²≤Z and Z'/(a+Z)² is the derivative of −1/(a+Z), integration and the positive-part estimate Z'_+/(a+Z)²≤cZ give

    ∫ Y/(a+Z)² ≤ B_*,
    ∫ |Z'|/(a+Z)² ≤ V_*.

The latter uses total variation = twice positive variation minus net change, with the coordinate −1/(a+Z) lying in [−1/a,0]. These are standard a priori estimate techniques; compare Foias–Guillopé–Temam, [CPDE 6 (1981), 329–359](https://doi.org/10.1080/03605308108820180). We use these actual attained budgets in the signed chiral identities.

Since D≤√(ZY) and A≤√(2E₀Z)/2, the helical estimate |Π|≤C_S³√(2A)D yields, without any smallness assumption,

    ∫ A² ≤ E₀L₀/2,
    ∫ D/(a+Z) ≤ √(L₀B_*),
    ∫ |Π|/(a+Z)^(5/4) ≤ P_*,
    P_*=C_S³ (2E₀)^(1/4)√(L₀B_*).                       (14)

For the third inequality, factor √Y/(a+Z) and use Z^(3/4)/(a+Z)^(1/4)≤√Z. There is also a completely unweighted, fractional-in-time dissipation estimate:

    ∫ √D ≤ B_*^(1/4) [L₀ + a^(2/3)(2L₀)^(1/3)(2/ν)^(2/3)]^(3/4).

To see this, Hölder on (Y/(a+Z)²)^(1/4) Z^(1/4)(a+Z)^(1/2) reduces to ∫Z^(1/3)(a+Z)^(2/3)≤L₀+a^(2/3)∫Z^(1/3); Hölder with e^(νt)Z gives ∫Z^(1/3)≤(2L₀)^(1/3)(2/ν)^(2/3).

### The changing coordinate participates in the chiral return

Let w(t)=(a/(a+Z(t)))^(3/2), positive on every finite trajectory. Define the completed signed budgets in the original flow by

    C_±^w(t) = w(t)A_±(t)+ν∫₀ᵗ w(s)D_±(s)ds.

The original chiral identities A_±'+νD_±=−Π/2 now give the **exact** changing-coordinate relation

    (C_±^w)' = w' A_± − wΠ/2,
    C_+^w(t)−C_-^w(t)−∫₀ᵗ w'(A_+−A_-)ds
      = w(0)(A_+(0)−A_-(0)).                             (15)

In particular the moving-coordinate term is retained rather than silently asserted to vanish. From (14), ∫wD≤a√(L₀B_*), ∫w|Π|≤a^(5/4)P_*, and

    |w'| A_± ≤ (3/4) a^(3/2)√(2E₀) |Z'|/(a+Z)².

Thus for **every** smooth datum, all cutoffs and all time, each completed chiral budget has a finite uniform total variation:

    TV(C_±^w;[0,∞)) ≤ (3/4)a^(3/2)√(2E₀)V_* + (1/2)a^(5/4)P_*.
                                                                    (16)

In particular C_±^w(t) is bounded by A(u₀) plus this explicit constant. Its signed transfer has finite weighted absolute integral. The signed high/high contribution also has finite weighted absolute integral: the low-frequency complement has ∫|L_K'|≤8 C_K E₀√(2E₀)/ν by the pointwise low-mode estimate used in (3), and w≤1.

There is a simultaneous bound for every choice of enstrophy level R>0: the scene {t:Z(t)>R} has measure at most L₀/R, and on its complement

    ∫_(Z≤R) D ≤ (a+R)√(L₀B_*),
    ∫_(Z≤R) |Π| ≤ (a+R)^(5/4)P_*.

These estimate the actual trajectory over all thresholds at once. In particular the ability to bound the signed completed budgets does not depend on restricting the initial data to one plane or one collection of packets.

**The weight is substantive.** Equations (14)–(16) are uniform original-data trajectory bounds, not the unweighted critical regularity estimate (9). The weight can approach zero at large Z. As an arithmetic test of the inference alone, on intervals of length n⁻² put Z=n², Y=n⁶, D=√(ZY)=n⁴. The bounds ∫Z=1 and ∫Y/(1+Z)²≤1 and ∫D/(1+Z)≤1 do not bound ∫D=n². These scalar traces are not claimed to satisfy the unforced PDE or its full energy identity. They show why one cannot remove the denominators by those integral budgets alone. Nothing here proves blowup; the unweighted early-interval trajectory bound on arbitrary untransported data has not been established.


### Unweighted signed-flux distribution and the cost of a high-enstrophy excursion

The native chiral relation yields an unweighted fractional-flux estimate. In $\Pi=-2\int(\Lambda u_+\times\Lambda u_-)\cdot u$, use $L^6$ for $u$, $L^2$ for one gradient and $L^3$ for the other. With $K=C_6 C_S$ as above, each choice gives
$$|\Pi|\le2K\sqrt Z\,\sqrt{Z_+D_-},\qquad
|\Pi|\le2K\sqrt Z\,\sqrt{Z_-D_+}.$$
Here $Z_\pm=\|\Lambda u_\pm\|_2^2$ and $D_\pm=\|\Lambda^{3/2}u_\pm\|_2^2$ are the quantities of the *same* velocity. Multiplying the two inequalities and using $4Z_+Z_-\le Z^2$, $4D_+D_-\le D^2$ yields
$$|\Pi|\le K Z\sqrt D.$$
Neither chirality is privileged or assumed small. Denote the unweighted $\int\sqrt D$ bound above by $J_*$. Cauchy–Schwarz with the original kinetic expenditure gives
$$\int_0^\infty\sqrt{|\Pi|}\,dt
\le \sqrt K\int_0^\infty\sqrt Z\,D^{1/4}dt
\le \sqrt{K L_0 J_*}. \tag{17}$$
In particular the time spent at $|\Pi|>P$ is at most $\sqrt{K L_0 J_*/P}$. The full signed chiral balances also give
$$\int_0^\infty\sqrt{|A_\pm'|}\,dt
\le\sqrt\nu J_*+\frac{1}{\sqrt2}\sqrt{K L_0 J_*}.$$
Both estimates hold uniformly on the original Galerkin trajectories. The time derivative is the actual signed derivative, not a separately assembled set of absolute mode contributions. A square-root integral does not control total variation. The signed high/high production has the same fractional integrability: subtract the low-mode complement bounded by $8C_K E_0\sqrt Z$; the exponentially weighted kinetic identity bounds $\int Z^{1/4}$, since Hölder gives $\int Z^{1/4}\le(2L_0)^{1/4}(3/\nu)^{3/4}$.

At the scalar test $Z=n^2,Y=n^6,D=n^4$ on duration $n^{-2}$, the product $Z\sqrt D$ has square-root integral exactly one; higher powers of this product need not be bounded by those scalar budgets. This is an arithmetic test of the estimates, not a family of fluid solutions. The unweighted full signed return requires a further relation.

**The native energy cost of a return.** On any interval on which Z>0, divide Z'≤c Z³ by Z², and use E'=-νZ:

    1/Z(t) ≥ 1/Z(s) − (c/ν)(E(s)−E(t)),   s≤t.              (18)

As long as the right side is positive this gives an explicit enstrophy upper bound in terms of the *actual energy already dissipated* since s. It yields a local certificate with no integration of an estimated higher norm and can be restarted at any known finite Z(s). If the flow reaches Z=0 it is the zero solution thereafter.

For any R>0 and any cutoff, consider the components of {t≥0: Z(t)>R/2} that reach Z≥R. Apart from at most one initial component, each contains an actual rising passage R/2→R. Equation (18) charges each such passage at least ν/(cR) of energy, equivalently ∫Z≥1/(cR). The passages are disjoint. Hence at most

    1 + c R E₀/ν

such components occur, and their total duration is at most 2 E₀/(ν R). The high set {Z≥R} is covered by these intervals (include endpoints). Dividing them into intervals of length at most R^(−2) yields a uniform cover using at most 1+c R E₀/ν+2 R E₀/ν intervals, with integer rounding upward. The duration, count, and coverage bounds hold simultaneously for every cutoff; the locations may depend on the cutoff. No claim that a single union over all cutoffs has this number of intervals is made.

This is a differentiated time-domain return: kinetic energy pays for repeated large excursions; a single excursion of unbounded height above its entry threshold is not excluded by the payment. The missing arbitrary-data ingredient is control of the concentrated signed return on those actual high episodes, not on the entire time axis indiscriminately. The bounds (17) and (18) supply a quantitative instrument for examining that concentration without replacing the original flow or clipping the sign.

### Where was the return paid?

Keep the entire occupation relation of the evolving enstrophy on any time interval $[s,t]$. For a Borel set $B\subseteq[0,\infty)$ write

$$\mu(B)=\int_s^t \mathbf1_B(Z)Z\,d\tau,\quad
  \rho(B)=\int_s^t\mathbf1_B(Z)Y\,d\tau,\quad
  \sigma(B)=\int_s^t\mathbf1_B(Z)|\Pi|\,d\tau.$$

These are measures of the same original Galerkin trajectory; $\nu\mu([0,\infty))=E(s)-E(t)$. Restrict $Z'+\nu Y\le cZ^3$ to the indicated values. The one-dimensional chain rule for the Lipschitz primitive $F_B(z)=\int_0^z\mathbf1_B(r)\,dr$ gives $\int_s^t\mathbf1_B(Z)Z'=F_B(Z(t))-F_B(Z(s))$ (the derivative of $Z$ vanishes almost everywhere on the preimage of the exceptional levels). Consequently

$$\nu\rho(B)\le c\int_B r^2\,d\mu(r)+\int_{Z(t)}^{Z(s)}\mathbf1_B(r)\,dr.$$

The endpoint integral is signed. On a partial interval check its sign before dropping it. Put $K_\Pi=C_S^3(2E_0)^{1/4}$. The estimate preceding (14) gives $|\Pi|\le K_\Pi Z^{3/4}\sqrt Y$. Cauchy–Schwarz on the selected times therefore gives

$$\sigma(B)^2\le K_\Pi^2\left(\int_B \sqrt r\,d\mu(r)\right)\rho(B).$$

The same measures yield $\int_s^t\mathbf1_B(Z)D\le\sqrt{\mu(B)\rho(B)}$. There is a second simultaneous bound furnished by (17)'s pointwise product and $D\le\sqrt{ZY}$:
$$\sigma(B)\le K\left(\int_B r^{2/3}\,d\mu(r)\right)^{3/4}\rho(B)^{1/4}.$$
Indeed $\int_B Z^{5/4}Y^{1/4}\,dt$ is bounded by Hölder with exponents $4/3$ and $4$. This keeps the actual occupation measures rather than supplying separate extreme values for the two norms. Thus each set of occupied enstrophy values, even a disconnected one, carries a certified simultaneous energy expenditure, dissipation and transfer relation. For bounded $B$ all these estimates are uniform in cutoff using the kinetic budget; for unbounded $B$ the corresponding moment may be infinite. Disjoint sets add their actual energies and endpoint integrals, rather than each being charged the entire initial budget. The threshold and weighted bounds above are particular readings of this measure inequality. For $B$ spanning the entire attained range, controlling its second moment uniformly is not supplied by the kinetic balance alone. This is an unweighted distribution of the original production, rather than an assertion of a uniform unweighted time integral.

### All upward occurrences share the actual energy payment

The excursion counts at separate levels are not independent. On any finite original trajectory interval let $n_+(r)$ and $n_-(r)$ count the upward and downward passages through the level $r>0$ (for almost every level). The one-dimensional area formula applied to positive and negative variation gives, for every Borel $B\subset(0,\infty)$,

$\int_B\frac{n_+(r)}{r^2}\,dr
=\int_s^t\mathbf1_B(Z)\frac{(Z')_+}{Z^2}\,d\tau
\le c\mu(B).$

Here the last inequality is the attained $Z'\le c Z^3$, not a further trajectory assumption. The signed passage count is exactly $n_+(r)-n_-(r)=\mathbf1_{\{Z(t)>r\}}-\mathbf1_{\{Z(s)>r\}}$ almost everywhere, by the same chain rule as the occupation inequality. Thus the positive passage measure $n_+(r)r^{-2}dr$ is dominated by the actual occupation energy measure $c\mu$ simultaneously on every set of levels. For any family of disjoint level sets the payments add; the total charge is at most $c(E(s)-E(t))/\nu$, rather than assigning the entire energy budget independently to every threshold. At a regular crossing level this says that each actual upward occurrence contributes at least $1/(c r^2)$ to the occupation density in the level coordinate. Stationary occurrences are not counted as crossings, but their occupation energy remains in $\mu$.

For intervals with the same endpoint enstrophy, the endpoint term in the attained dissipation inequality vanishes for *every* level set, not merely after summing. This gives $\rho\le(c/\nu)r^2\mu$. The simultaneous transfer relation then yields $d\sigma/d\mu\le K_\Pi\sqrt{c/\nu}\,r^{5/4}$ almost everywhere (use the Cauchy–Schwarz inequality on each measurable set, or condition on the occupied value). The strengthened simultaneous product yields in addition $d\sigma/d\mu\le K(c/\nu)^{1/4}r$ almost everywhere: restrict to a shrinking level interval, use $\rho\le(c/\nu)r^2\mu$ and the weighted Hölder bound, then differentiate measures on the real line. Equivalently apply conditional Hölder at the occupied value. This lowers the power of the flux cost from $5/4$ to $1$ for the actual returning intervals. The analogous dissipation density for $D$ is bounded by $\sqrt{c/\nu}\,r$. These statements include multiple returning time intervals by adding their actual measures. They refine the local expenditure and return relation without replacing a signed primitive by a count or inferring control of an unbounded higher moment.

### When different intervals pay one another’s endpoint terms

Keep finitely many original intervals $[s_i,t_i]$ with positive weights $w_i$. Write $\bar\mu,\bar\rho,\bar\sigma$ for the corresponding weighted sums. The boundary contribution on $B$ is exactly $\int_B b(r)\,dr$ with

$$
b(r)=\sum_i w_i\big(\mathbf1_{Z(s_i)>r}-\mathbf1_{Z(t_i)>r}\big).
$$

It is nonpositive for every Borel selection precisely when the weighted terminal levels dominate the initial levels at every threshold. Sufficiency follows by integration. For necessity use the positive set of this finite right-continuous step function. Thus every return estimate above obtained by dropping this term holds also under this one-sided collective condition. In particular $\nu\bar\rho\le c r^2\bar\mu$ as measures and $d\bar\sigma/d\bar\mu\le K(c/\nu)^{1/4}r$ almost everywhere by the same Hölder argument on the weighted disjoint union.

For equally weighted levels $4\to1$ and $1\to5$ the first interval alone incurs a positive term. Together only the negative contribution from 4 to 5 remains. This is endpoint arithmetic, with no assertion that a chosen list is attained by a solution. Equal total endpoint sums alone fail, as $1\to2$ and $3\to2$ show above level two. On one trajectory the actual time weight is $\sum_i w_i\mathbf1_{[s_i,t_i]}$. A bound of one almost everywhere on it allows charging the union to a single kinetic budget. Otherwise retain multiplicity. This is the [incidence cancellation law](https://github.com/TheCosmicPattern/relational-distinction/blob/main/NOTATION.md#where-a-carry-cancels) applied to every threshold. It does not supply the missing uniform higher moment.

**Sharp cost when dominance fails.** For the same intervals the smallest uniform additive allowance for the signed endpoint term over every Borel selection is $\int b_+(r)\,dr$. The positive set attains it. More precisely the least nonnegative correcting measure is $b_+(r)\,dr$, by testing each selection intersected with that positive set. For $1\to2$ and $3\to2$ the total vanishes and the exact allowance is one. Inserting a time cut into any interval with the same weight on both pieces cancels the intermediate threshold record identically. Taking positive parts separately before recombination can therefore overcharge the estimate. The [whole determines the magnitude](https://github.com/TheCosmicPattern/relational-distinction/blob/main/NOTATION.md#which-norm-does-the-whole-determine) through the available selections. Here the allowance is one-sided, so it need not be symmetric.

## 7. What is closed, and what cannot honestly be inferred

- The signed primitive is **uniformly bounded** on all passing finite trajectories, and globally on both explicitly constructed large-data classes; the full multi-reference return also controls arbitrarily many separated full nonlinear packets with critical amplification independent of dilation. The actual finite-space residual, cross interactions, time derivative, and initial tail enter independently of the resolution being certified.
- Equations (12)–(13) close the unweighted critical trajectory for arbitrary-amplitude separated nonlinear planes and the regular carrier of every smooth datum, respectively. Equations (14)–(16) close the weighted signed budgets in the original flow for every datum. Neither the nonconjugate swaps nor the changing weight may be removed without a further proof.
- The high/high clipped-reading counterexample does not disprove these findings, as the proof never requires energy-only control of clipping.
- A time-uniform critical bound for arbitrary data on the entire early interval [0,T₀] has not been proved. In particular the existence of a passing finite certificate for every smooth datum is not inferred from the helical identities. This is the unforced periodic question (B), distinct from the smooth externally forced finite-time breakdown for (C)/(D) announced [September 8, 2026](https://openai.com/index/navier-stokes-solution/) and acknowledged as an apparent settlement by [CMI on September 11](https://www.claymath.org/news/navier-stokes-announcement/). No adjudication of that proof is made here. No parity reduction from arbitrary data is known here.
- The finite tests are not a numerical Navier–Stokes solver or a Lean proof of the continuum. No claim of priority over the existing a-posteriori regularity and large-data literature is made. The specific contribution is the signed helical residual settlement, convergent finite-interface form enclosure, and explicit returned-interaction construction in this corpus.

## Provenance and replay

Canonical earlier source: [Navier–Stokes manuscript](../../arxiv_submission/NavierStokes_Residual.tex); [signed high/high return](high_high_signed_return.md). Other branches should link here rather than copy this proof. See [Face IV](https://github.com/TheCosmicPattern/axioms/blob/main/axioms/residual_closure.md) for source fibers, residual and closure gates.

Related established methods: Chernyshenko, Constantin, Robinson & Titi, *A posteriori regularity of the three-dimensional Navier–Stokes equations from numerical computations*, J. Math. Phys. 48 (2007), [arXiv:math/0607181](https://arxiv.org/abs/math/0607181); Chemin & Gallagher, *On the global wellposedness of the 3-D Navier–Stokes equations with large initial data*, Ann. Sci. ENS 39 (2006), [arXiv:math/0508374](https://arxiv.org/abs/math/0508374); Chemin, Gallagher & Paicu, [Annals 173 (2011), 983–1012](https://annals.math.princeton.edu/2011/173-2/p09). Compare Fefferman's [official problem statement](https://www.claymath.org/wp-content/uploads/2022/06/navierstokes.pdf). This work does not claim to originate a-posteriori regularity, oscillatory large-data constructions, or eventual regularity.

Run `python3 -OB explore/verification/verify_trajectory_return.py`. The verifier uses exact rational/integer arithmetic for the Fourier interaction, interface Schur test, forcing moments, signed-balance arithmetic, and both global certificates (including the exact chiral-product inequality, scalar half-power control, all m=1..100 multi-packet budgets, independent nonlinear planar scenes, occupied-site swap involution, strict transport budgets, the moving-weight product rule and precise failing twins). The continuum estimates and standard embedding/continuation are supplied by the proofs above, not by finite checks.
