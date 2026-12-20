# Notation

Every symbol in this repository uses standard PDE and Hilbert-space conventions:

- $\mathbb{T}^3 = (\mathbb{R}/2\pi\mathbb{Z})^3$: periodic 3-torus with normalized Haar measure.
- $\Lambda = (-\Delta)^{1/2}$: Fourier multiplier $|k|$ on mean-zero periodic fields.
- $P$, $P_N$: Leray solenoidal projector and spherical Fourier cutoff $|k| \le N$.
- $V = \Lambda^{-1}\operatorname{curl}$: self-adjoint unitary helical involution ($V^2 = I$) on solenoidal fields.
- $P_\pm = \frac{1}{2}(I \pm V)$, $u_\pm = P_\pm u$: positive and negative helicity components ($\operatorname{curl} u_\pm = \pm \Lambda u_\pm$).
- $P_{\mathrm{par}}u(x) = -u(-x)$: spatial parity involution ($P_{\mathrm{par}}V = -VP_{\mathrm{par}}$).
- $A = \frac{1}{2}\|\Lambda^{1/2}u\|_2^2 = A_+ + A_-$, $D = \|\Lambda^{3/2}u\|_2^2 = D_+ + D_-$, $H = \frac{1}{2}\langle u, \operatorname{curl} u\rangle = A_+ - A_-$.
- $\Pi(u) = \operatorname{Re}\langle \Lambda u, (u\cdot\nabla)u\rangle$: signed critical-energy production rate ($\dot{A} + \nu D = -\Pi$).
- $\mathcal{S}_V(\Lambda^{1/2}u) = \|P_-\Lambda^{1/2}u\|_2^2 = 2A_-$: helical packing distance from $\mathrm{Fix}(V)$.
- $R_a u(x)=-u(2a-x)$ is polar reflection about $a$. Its fixed part $v_a=(I+R_a)u/2$ is odd in centered coordinates. The complementary field $w_a=(I-R_a)u/2$ is even. Here $v_a,w_a$ are full fields, distinct from the curl projections $u_\pm$.
- $d_*$ and $z_*$ take the least instantaneous dissipation and enstrophy respectively over the two helical components and all $v_a$. The minima can be realized at different centers.
- $T_e$ is the signed contribution of an ordered Fourier triple to $\Pi$. Negative $T_e$ contributes to growth. The signed length determinant in NS6 has the opposite orientation to $W_s$. Its amplitude is a separate variable.
- In NS6, $r=\Lambda^{1/2}u$ has $\langle r,Vr\rangle=2H$. The example gives $30=25+5$ and $2H=20$. Its lost square is $(30-2H)/2=5$.
- A cover assigns a weight $b_j$ to each frequency and component. The cost uses $b_j^2$. The dual accumulates loads at each shared frequency before squaring. Conjugates share one weight and their costs add.
- $M(t)$ is the running maximum of $A$. The record set $\mathcal R$ requires $A=M$ and positive derivative. The allowance is $L(A)^2$ per frequency. This scalar function $L$ in the record argument is separate from the earlier heat operator.
- $a_e^2$ is the demand from the normalized transfer in the record argument, $w_e=\lvert T_e\rvert/a_e^2$ its growth per unit demand. $G_c$ retains the occurrences left after vertex removal. $G_{\rm rem}$ is the least unpaid growth under fractional assignments. Both retain $S$ and $\nu D$ separately.
- For increments $a=u(x+h)-u(x)$ and $b=u(x)-u(x-h)$, $v=a+b=2v_x(x+h)$ and $d=a-b=2(w_x(x+h)-w_x(x))$. Here $r=|h|$ is a distance. The reading $W$ uses both the direction of $h$ and the projection onto $d$. It differs from the helical coefficient $W_s$.
- The measure $\mu$ on pairs $(x,h)$ has mass $Z$. The density $6c/r$ relative to $\mu$ integrates to $D$. The displacement $h$ runs through all of three-dimensional Euclidean space, including different lifts of the same torus displacement.
- $J_F$ uses the Fourier assignment and $J_X$ the spatial region $B$ at the very same record. $U$ in Theorem 17 is the part of $B$ with $W>L(A)$. $D_U$ integrates the dissipation density there. The letter $U$ earlier denotes a frequency subset in a cut.
- $Tq$ tests the directed difference in a comparison field $q$ on the ordered endpoints selected by $u$. The threshold $m$ is the full length of that increment in $u$. $Q$ is the least squared gradient norm with $Tq\ge m$ almost everywhere on $U$. The time horizon $T$ and the individual Fourier transfers $T_e$ are separate uses.
- At a record $t$ with both remainders positive and $Q(t)>16Z_0$, $q_t$ is the unique minimizer, with $Z_0=\|\nabla u_0\|_2^2$. Project its high frequencies and evolve by heat for duration $t-s$ to obtain the normalized test $\phi_t(s)$. The last crossing $\sigma_t$ of the gradient pairing fixes $I_t=(\sigma_t,t]$.
- $F_t$ is supported on $I_t$ and divides $\phi_t$ by the interval length and $\sqrt{Q(t)}$. $G(t,r)$ pairs two such tests in time and gradient energy. Here $r$ is another record time. The mass $d\gamma=b(t)\,dt$ retains the lesser of the two signed remainders after division by $L(A)$. Positive removal gives $S_\infty$, signed removal gives $R_\infty$. Their bounds concern different quantities.
- In Theorem 20, $X$ integrates the sum of fourth powers of both increments over $U$ against $r^{-4}\,dx\,dh$. The functional represented by $g$ uses both cubic loads on that region. Its minimum field and cost are $q^\circ,Q^\circ$. The factor $\eta^\circ$ uses the signed excess in the actual direction, $D^\circ$ its weighted dissipation. The scalars $\alpha,\tau$ retain the losses in the fourth-power and Cauchy–Schwarz bounds.
