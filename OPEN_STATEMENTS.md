# Open Statements

The repository separates proved theorems, conditional criteria, and the open Millennium problem using the theorem DAG and claim-typing gate.

## Open target: arbitrary-data early trajectory

For arbitrary smooth mean-free divergence-free data on the periodic three-torus and every viscosity, establish a cutoff-uniform critical trajectory bound on the finite early interval ending at the deterministic time `T₀` in [Uniform late-time closure](docs/analysis/trajectory_return.md#4-unconditional-late-time-closure-for-every-initial-datum). A passing [full residual certificate](docs/analysis/trajectory_return.md#2-the-cutoff-uniform-trajectory-theorem), or a uniform one-sided bound on the signed high/high primitive, suffices; the earlier one-chirality criteria are also valid routes.

**Closed:** after T₀ the critical bound and integrated dissipation are uniform in every cutoff for all data. The explicit corrected heat family (including its critical perturbation ball) passes for all time. The full nonlinear multi-reference theorem also closes for arbitrarily many separated packets with amplitude proportional to frequency and unbounded initial Fourier-critical norm across the family. The amplification bound does not depend on dilation or the Galerkin cutoff. The critical bound follows for any particular finite trajectory whose full residual certificate passes. A certificate exists for any regular finite solution branch, but guaranteed success for arbitrary initial data on the early interval is not established.

**Not closed:** universal passage through that early interval; an arbitrary datum has not been shown to admit a passing multiscale decomposition. Parity-fixed flow is a proper subscene, not equivalent to instantaneous zero helicity; proving the subscene alone does not prove the entire periodic problem. The [fixed-energy clipping obstruction](docs/analysis/high_high_signed_return.md) rules out substituting a clipped, unsigned production bound for the signed return. It does not disprove the signed criterion.

The [Clay problem statement](https://www.claymath.org/wp-content/uploads/2022/06/navierstokes.pdf) requires arbitrary smooth data for its periodic existence alternative.
