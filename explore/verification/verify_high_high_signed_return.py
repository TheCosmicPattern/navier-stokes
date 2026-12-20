#!/usr/bin/env python3
"""Exact initial slice of the signed high/high production obstruction."""

from fractions import Fraction as F


def check(condition, label):
    if not condition:
        raise RuntimeError(label)


def cross(a, b):
    return tuple(a[(i+1) % 3]*b[(i+2) % 3] - a[(i+2) % 3]*b[(i+1) % 3]
                 for i in range(3))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def scaled(n, a):
    return tuple(n*x for x in a)


def read(n, sin_y, cutoff=0):
    cx, sx = F(3, 5), F(4, 5)
    c2x, s2x = cx*cx-sx*sx, 2*sx*cx
    v = (sin_y, 0, sx-s2x)
    first = int(n > cutoff)
    second = int(2*n > cutoff)
    lam = scaled(n, (first*sin_y, 0, first*sx-2*second*s2x))
    omega = scaled(n, (0, -first*cx+2*second*c2x, 0))  # cos(Y)=0 at both witnesses
    a = tuple(F(x+y, 2) for x, y in zip(lam, omega))
    b = tuple(F(x-y, 2) for x, y in zip(lam, omega))
    q = dot(cross(a, b), v)
    check(q == dot(cross(omega, lam), v)/2,
          "helical and direct reads must agree")
    if first and second:
        check(q == n*n*sin_y*(cx-2*c2x)*s2x/2, "three-mode initial formula")
    return q, dot(a, a), dot(b, b), dot(v, v)


def main():
    # The factor sin Y is orthogonal to constants for every X, not just
    # cancelled by a sampled pair. This signed mean uses exact Fourier support.
    # In the separated formula the X factors have cos modes 1,2 and sin mode 2.
    support = {(x1+x2, y) for x1 in (-2, -1, 1, 2)
               for x2 in (-2, 2) for y in (-1, 1)}
    check((0, 0) not in support, "initial signed mean must vanish")
    modes = ((0, 1), (1, 0), (2, 0))
    energies = (F(1, 2),)*3
    lengths = (1, 1, 2)
    check(sum(energies)/2 == F(3, 4), "fixed initial kinetic energy")
    check(sum(e*k*k for e, k in zip(energies, lengths)) == 3, "base enstrophy")
    for n in (1, 2, 7, 64, 512):
        p, a2, b2, v2 = read(n, 1)
        neg, *_ = read(n, -1)
        check(p == n*n*F(348, 625) and neg == -p, "signed local production")
        r2 = max(p, 0)**2/(max(a2, b2)*v2)
        check(r2 == n*n * F(348, 625)**2/(max(read(1, 1)[1:3])*v2),
              "clipped reading gains N²")
        check(r2 > 0 and max(neg, 0) == 0, "clipping is not signed return")
        cuts = (n-1, n, 2*n)
        retained = [sum((n*x)**2+(n*y)**2 > k*k for x, y in modes) for k in cuts]
        check(retained == [3, 1, 0], "strict cutoff boundary")
        for sign in (-1, 1):
            below, middle, empty = (read(n, sign, cutoff) for cutoff in cuts)
            check(below[0] == sign*n*n*F(348, 625), "all three modes")
            check(middle[0] == sign*n*n*F(336, 625), "one high mode against the full velocity")
            check(empty == (0, 0, 0, v2), "empty high band leaves the full velocity in place")
    print("high/high signed return: exact helical vectors, signed mean, clipping, three cutoff bands and N² scaling passed")


if __name__ == "__main__":
    main()
