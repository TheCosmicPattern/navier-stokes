# Return the trajectory, not just the reading

**Cutoff-uniform helical residual closure and global large-data constructions** · 2026-12-18

A measurement can be zero because its terms cancel, or because there was nothing to measure. Those are different scenes. The [signed high/high return](high_high_signed_return.md) supplies an exact fluid example: clipping local production creates a divergent diagnostic on smooth trajectories, while its signed primitive becomes small. The following result closes the actual primitive for certified data, including two explicit fully three-dimensional, interacting, unbounded-energy constructions, the second with an unrestricted number of nonlinear separated packets and amplitude proportional to frequency. It also gives an unconditional late-time bound for every datum.

**Standing:** all statements below are proved under their stated hypotheses; there is no assertion that every arbitrary initial datum passes the finite-time certificate. A general proof of that assertion would solve the open periodic Navier–Stokes problem.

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

C is already solenoidal, nonzero, with squared frequency 2 in all its modes. W uses all three spatial coordinates. Thus w₀=e^(−s)W, w₁=−s e^(−2s) C exactly. This is a truly interacting three-dimensional return, not a rebranding of a linear shear.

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

**What this adds to the earlier closure.** Amplitude now grows as N rather than √N, and the reference retains arbitrary numbers of simultaneously interacting packets. The cross-return is paid by scale separation, not by denying the higher relations. The Fourier bound (5) is the torus counterpart of Lei–Lin's established small-data method ([CPAM 64 (2011), 1297–1304](https://doi.org/10.1002/cpa.20361)); large-data superposition and nonlinear smallness also have substantial precedent in Chemin–Gallagher ([2006](https://arxiv.org/abs/math/0508374), [2009](https://www.sciencedirect.com/science/article/pii/S0294144908000140)). The contribution here is the explicit multi-cutoff return (8)–(11) into the signed helical balance, including the prefactor independent of the dilation, not a claim of priority for these methods. For arbitrary data, a partition into such sufficiently separated and individually controlled packets has not been shown to exist. Merging all packets into a single block with uncontrolled X_−1 would merely reintroduce the original arbitrary-data problem.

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

## 5. What is closed, and what cannot honestly be inferred

- The signed primitive is **uniformly bounded** on all passing finite trajectories, and globally on both explicitly constructed large-data classes; the full multi-reference return also controls arbitrarily many separated full nonlinear packets with critical amplification independent of dilation. The actual finite-space residual, cross interactions, time derivative, and initial tail enter independently of the resolution being certified.
- The high/high clipped-reading counterexample does not disprove these findings, as the proof never requires energy-only control of clipping.
- A time-uniform critical bound for arbitrary data on the entire early interval [0,T₀] has not been proved. In particular the existence of a passing finite certificate for every smooth datum is not inferred from the helical identities. The general Clay problem remains open. No parity reduction from arbitrary data is known here.
- The finite tests are not a numerical Navier–Stokes solver or a Lean proof of the continuum. No claim of priority over the existing a-posteriori regularity and large-data literature is made. The specific contribution is the signed helical residual settlement, convergent finite-interface form enclosure, and explicit returned-interaction construction in this corpus.

## Provenance and replay

Canonical earlier source: [Navier–Stokes manuscript](../../arxiv_submission/NavierStokes_Residual.tex); [signed high/high return](high_high_signed_return.md). Other branches should link here rather than copy this proof. See [Face IV](https://github.com/TheCosmicPattern/axioms/blob/main/axioms/residual_closure.md) for source fibers, residual and closure gates.

Related established methods: Chernyshenko, Constantin, Robinson & Titi, *A posteriori regularity of the three-dimensional Navier–Stokes equations from numerical computations*, J. Math. Phys. 48 (2007), [arXiv:math/0607181](https://arxiv.org/abs/math/0607181); Chemin & Gallagher, *On the global wellposedness of the 3-D Navier–Stokes equations with large initial data*, Ann. Sci. ENS 39 (2006), [arXiv:math/0508374](https://arxiv.org/abs/math/0508374); Chemin, Gallagher & Paicu, [Annals 173 (2011), 983–1012](https://annals.math.princeton.edu/2011/173-2/p09). Compare Fefferman's [official problem statement](https://www.claymath.org/wp-content/uploads/2022/06/navierstokes.pdf). This work does not claim to originate a-posteriori regularity, oscillatory large-data constructions, or eventual regularity.

Run `python3 -OB explore/verification/verify_trajectory_return.py`. The verifier uses exact rational/integer arithmetic for the Fourier interaction, interface Schur test, forcing moments, signed-balance arithmetic, and both global certificates (32,702 exact checks, including all m=1..100 multi-packet budgets and an insufficient-separation failing twin). The continuum estimates and standard embedding/continuation are supplied by the proofs above, not by finite checks.
