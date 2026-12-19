# Errata

- **2026-12-14 (Initial release):** Caught and corrected sign convention in `waleffe_heterochiral_ppm` (`W_crit(k, p, q; 1, 1, -1) = 2*q*(k - p)`) during pure-`Init` Lean 4 verification before initial commit.

- **2026-12-18:** Parity-fixed implies zero helicity, not conversely. The completed chiral budget remains conserved while instantaneous helicity can leave zero; see the exact heat-mode witnesses in [trajectory return](docs/analysis/trajectory_return.md#helicity-zero-is-not-a-parity-predicate). The open target now explicitly concerns arbitrary data rather than suggesting parity is sufficient.
- **2026-12-18:** The cofactor transfer line requires rank two of the energy/helicity rows. The rank-one case has a two-dimensional admissible algebraic kernel; radial spectral flux still vanishes by energy conservation. The two-reader packing determines the critical symbol in its declared scene, not the nonzero value of a realized triad transfer.
