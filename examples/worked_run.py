#!/usr/bin/env python3
"""
worked_run.py -- <0.1s concrete tour of the Helical Involution & Chiral-Surplus
architecture for 3D periodic Navier--Stokes.
"""

if not __debug__:
    raise SystemExit("Refuse optimized Python: all checks must remain active.")

from fractions import Fraction
from itertools import product
from math import isqrt


def waleffe_crit(k: int, p: int, q: int, sk: int, sp: int, sq: int) -> int:
    return k * (sp * p - sq * q) + p * (sq * q - sk * k) + q * (sk * k - sp * p)


def wave_transfers(sign, amplitudes=(1, 1, 1)):
    """Ordered transfers and viscous weight with real amplitudes at radii 3, 4, 5."""
    modes = {(3, 0): (0, 1, 0), (0, 4): (0, 0, 1),
             (3, 4): (0, 0, -1j)}
    a, b, c = amplitudes
    amplitude = {3: sign*a, 4: sign*b, 5: sign*c}
    modes.update({(-x, -y): tuple(v.conjugate() for v in row)
                  for (x, y), row in list(modes.items())})
    radius = {p: isqrt(p[0]**2 + p[1]**2) for p in modes}
    transfers = {}
    direct = 0
    for p, q in product(modes, repeat=2):
        k = (-p[0] - q[0], -p[1] - q[1])
        if k not in modes:
            continue
        advect = modes[p][0]*q[0] + modes[p][1]*q[1]
        pairing = sum(v*w for v, w in zip(modes[q], modes[k]))
        term = (1j*advect*pairing).real
        assert term.is_integer()
        contraction = int(term) * amplitude[radius[p]] * amplitude[radius[q]] * amplitude[radius[k]]
        direct -= radius[k]*contraction
        production = Fraction(radius[q]-radius[k], 2)*contraction
        if production:
            transfers[p, q, k] = production
    assert sum(transfers.values()) == direct
    return transfers, sum(r**3 * amplitude[r]**2 for r in radius.values())


def main() -> None:
    print("=== 3D Navier-Stokes: Helical Involution V = Lambda^{-1} curl Tour ===")
    # 1. Exact Pythagorean triad (3, 4, 5)
    k, p, q = 3, 4, 5
    print(f"1. Pythagorean triad |k|={k}, |p|={p}, |q|={q}:")
    print(f"   Homochiral (+,+,+): W_crit = {waleffe_crit(k, p, q, 1, 1, 1)}  (exact zero)")
    print(f"   Homochiral (-,-,-): W_crit = {waleffe_crit(k, p, q, -1, -1, -1)}  (exact zero)")
    print(f"   Heterochiral (+,+,-): W_crit = {waleffe_crit(k, p, q, 1, 1, -1)} = 2*q*(k-p) = {2*q*(k-p)}")
    print(f"   Heterochiral (+,-,+): W_crit = {waleffe_crit(k, p, q, 1, -1, 1)} = 2*p*(q-k) = {2*p*(q-k)}")
    # Group the same expression by the three signs: k(q-p), p(k-q), q(p-k).
    for sk, sp, sq in product((-1, 1), repeat=3):
        assert waleffe_crit(k, p, q, sk, sp, sq) == 3*sk - 8*sp + 5*sq

    # 2. Exact chiral-surplus conservation lock
    Ap0, Am0 = Fraction(7, 2), Fraction(3, 2)
    H0 = Ap0 - Am0
    # Suppose negative chirality budget AmT + nu*intDm = M = 10, with common nonlinear flux F = 17/2:
    AmT, intDm = Fraction(4, 1), Fraction(6, 1)
    F = AmT - Am0 + intDm
    # Twin equation forces ApT + nu*intDp = H0 + AmT + nu*intDm = 12:
    ApT_plus_intDp = H0 + AmT + intDm
    assert ApT_plus_intDp - Ap0 == F
    print(f"2. Chiral-surplus conservation: H(0)={H0}, Am(T)+nu*int(D_-)={AmT+intDm}")
    print(f"   => Ap(T)+nu*int(D_+) = {ApT_plus_intDp}. The two budgets differ by H(0).")

    # 3. Failing twin contrast: unsigned/averaged triad destroys homochiral vanishing
    W_unsigned = k * (p + q) + p * (q + k) + q * (k + p)
    assert W_unsigned == 94
    print(f"3. Replacing the signed differences by sums gives {W_unsigned}, even for equal signs.")
    # A circular shear of radius r and squared norm m has H = ±rm/2.
    # The heat equation multiplies this contribution by exp(-2 nu r² t).
    shears = [(-1, 2), (2, 1)]  # curl eigenvalue, squared norm
    helicity = sum(Fraction(k*m, 2) for k, m in shears)
    slope = -sum(k**3*m for k, m in shears)
    assert (helicity, slope) == (0, -6)
    # At either radius, a linearly polarized wave splits its energy equally
    # between the two curl signs. Each sign has the same heat decay there.
    balanced = [(sign * abs(k), Fraction(m, 2))
                for k, m in shears for sign in (-1, 1)]
    for k, m in shears:
        at_radius = [(j, energy) for j, energy in balanced if abs(j) == abs(k)]
        assert sum(energy for j, energy in at_radius) == m
        assert sum(j*energy for j, energy in at_radius) == 0
    print("4. Both shears start at zero helicity with the same energy at each radius.")
    print("   Circular polarization gives H'(0) = -6 nu. With linear polarization H stays zero.")

    edges = [(0, 1, 2), (0, 3, 4)]
    incidence = [sum(i in e for e in edges) for i in range(5)]
    weights = [Fraction(n, 4) for n in incidence]
    assert all(sum(weights[i] for i in e) == 1 for e in edges)
    cost = sum(w*w for w in weights)
    # Summing both cover inequalities and applying Cauchy-Schwarz gives this lower bound.
    assert cost == Fraction(len(edges)**2, sum(n*n for n in incidence)) == Fraction(1, 2)
    print("5. Sharing one mode lets two triples attain squared cover cost 1/2.")

    forward, dissipation = wave_transfers(1)
    reverse, other_dissipation = wave_transfers(-1)
    assert len(forward) == 4 and set(forward.values()) == {2}
    assert reverse == {edge: -v for edge, v in forward.items()}
    modes = {k for edge in forward for k in edge}
    demand = {edge: (2*v/Fraction(3*4))**2 for edge, v in forward.items()}
    assert set(demand.values()) == {Fraction(1, 9)}
    load = {k: sum(d/3 for edge, d in demand.items() if k in edge) for k in modes}
    assert len(load) == 6 and set(load.values()) == {Fraction(2, 27)}
    assert sum(demand.values()) == 6*max(load.values())
    capacity = max(load.values())
    assert all(d > capacity for d in demand.values())
    print("6. Four transfers each need 1/9. Splitting each across its three frequencies")
    print(f"   uses {capacity} at each of six frequencies. Six smaller allowances sum to less than {sum(demand.values())}.")

    assert dissipation == other_dissipation == 432
    viscous_loss = Fraction(dissipation, 108)
    slopes = tuple(sum(field.values()) - viscous_loss for field in (forward, reverse))
    assert slopes == (4, -12)
    # At the smaller capacity allocate 1/200 at each incidence.
    share = Fraction(1, 200)
    assert all(3*share <= d for d in demand.values())
    assert all(sum(share for edge in forward if k in edge) == Fraction(1, 100) for k in modes)
    residual = sum(v*(1-3*share/demand[e]) for e, v in forward.items()) - viscous_loss
    assert residual == Fraction(73, 25)
    print(f"7. Reversing the field changes the initial rate from 4 to -12. "
          f"At capacity 1/100 the allocation leaves a residual of {residual}.")
    at_three, d_three = wave_transfers(1, (4, 1, 1))
    at_five, d_five = wave_transfers(1, (1, 1, 4))
    assert at_three == at_five == {edge: 4*v for edge, v in forward.items()}
    assert (d_three, d_five) == (1242, 4182)
    rates = tuple(sum(at_three.values()) - Fraction(d, 108) for d in (d_three, d_five))
    assert rates == (Fraction(41, 2), Fraction(-121, 18))
    print(f"8. Moving amplitude 4 from radius 3 to radius 5 preserves all four transfers. "
          f"The initial rate changes from {rates[0]} to {rates[1]}.")
    print("WORKED RUN PASSED.")


if __name__ == "__main__":
    main()
