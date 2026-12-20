#!/usr/bin/env python3
"""
worked_run.py -- <0.1s concrete tour of the Helical Involution & Chiral-Surplus
architecture for 3D periodic Navier--Stokes.
"""

if not __debug__:
    raise SystemExit("Refuse optimized Python: all checks must remain active.")

from fractions import Fraction
from itertools import product


def waleffe_crit(k: int, p: int, q: int, sk: int, sp: int, sq: int) -> int:
    return k * (sp * p - sq * q) + p * (sq * q - sk * k) + q * (sk * k - sp * p)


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
    print("WORKED RUN PASSED.")


if __name__ == "__main__":
    main()
