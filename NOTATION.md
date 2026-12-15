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
