# Open Statements

## Open Target (`open:ns_endpoint`)

For every smooth mean-zero divergence-free datum on the periodic three-torus, every positive viscosity and every finite time horizon, bound the time integral of the least chiral or reflected dissipation uniformly in the Galerkin cutoff.

Let $u_N$ solve the unforced Galerkin equations from the truncated initial datum $P_Nu_0$. At each time consider its two helical components $u_{N,\pm}=(u_N\pm\Lambda^{-1}\operatorname{curl}u_N)/2$ and its odd part about each point $a$ of the torus, $v_a(x)=(u_N(x)-u_N(2a-x))/2$. Measure each field by $D(f)=\|\Lambda^{3/2}f\|_2^2$, where $\Lambda=\sqrt{-\Delta}$. Prove
$$\sup_N\int_0^T\min\{D(u_{N,+}),D(u_{N,-}),\min_a D(v_a)\}\,dt<\infty.$$
The minimizing component or reflection center may change with time. One bound must hold for every cutoff $N$ at fixed datum, viscosity and horizon. Equivalently, bound the integrated minimum dissipation cost of the unsplit signed transfer cover. The late-time estimate already supplies a common time $T_0$ beyond which the full dissipation has bounded integral. The remaining estimate concerns the evolution of the original datum up to $\min(T,T_0)$, including its interaction with the complementary field.

Such a bound would give global smoothness and uniqueness for the unforced periodic problem. For data with no reflection symmetry, the estimate must also control how the field and its complementary part evolve together.

**Current standing** — Open.
