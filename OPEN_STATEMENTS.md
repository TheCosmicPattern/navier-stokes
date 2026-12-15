# Open Statements

This repository keeps a strict, machine-checked boundary (`tools/sop_gate.py --latex`, `LTX-0`) between proved results and open problems.

## Open Target (`open:ns_endpoint`)

- **Statement:** For every viscosity $\nu > 0$, finite horizon $T > 0$, and smooth mean-zero divergence-free parity-symmetric ($H = 0$) datum $u_0$ on $\mathbb{T}^3$, prove a cutoff-uniform bound
  $$\sup_N \int_0^T \min\!\bigl(\|\Lambda^{3/2} u_{N,+}(t)\|_2^2,\; \|\Lambda^{3/2} u_{N,-}(t)\|_2^2\bigr)\,dt \;<\; \infty$$
  depending only on $(u_0, \nu, T)$.
- **Consequence if closed:** By `Theorem 3` (`thm:one_half_closure`), this immediately yields uniform $L^\infty(0,T;\dot{H}^{1/2}) \cap L^2(0,T;\dot{H}^{3/2}) \hookrightarrow L^4(0,T;L^6)$ control and closes the periodic three-dimensional Clay Navier–Stokes global existence and smoothness problem unconditionally.
- **Current standing:** **Open.** `Proposition 5` (`prop:cubes`) rules out proving it from static energy-sphere bounds alone; closing it requires genuinely trajectory-coupled heterochiral phase depletion on the $H = 0$ sector.
