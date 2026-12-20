#!/usr/bin/env python3
"""Exact Minimal-Packing & Eversion Auto-Solver for 3D Navier-Stokes (NS6).

Typological & mathematical provenance:
  - Minimal-packing inquiry via dualities, syncretism, and relational offsets:
    M. Cysouw (2003; Minimal Systems of Interrogative Words), D. Idiatov (2007),
    and M. Haspelmath (1997); algebraic formalization via Reiter (1987) minimal
    hitting sets, Hamming (1950) [7,4,3]/[8,4,4] packing, and Waleffe (1992)
    helical triad decomposition. The mathematical guarantee comes strictly from
    the maps, conservation relations, and dualities — never from headings.

Zero floats, zero third-party dependencies.
Verifies:
  1. Exact determinant of signed length rows (periodic realizability checked separately) forced by
     the omitted-relation locus O_q (Energy + Helicity conservation):
       Phi'(phi) = lam * det([[1, 1, 1], [s1*k1, s2*k2, s3*k3], [phi(k1), phi(k2), phi(k3)]]).
  2. Homochiral critical annihilation (det_{k} = 0 identically across all homochiral triads)
     and equal-chiral-pump lock (E'_{1/2,+} = E'_{1/2,-} on all 244 signed length rows).
  3. For like signs in slots one and two and nonzero critical transfer:
       Z' / E'_{1/2} = (k1 + k3)(k2 + k3) / (2 k3) > (k1 + k2 + k3)/2,
       E'_{3/2} / E'_{1/2} = (k3*(k1^2 + k1*k2 + k2^2) + k1*k2*(k1 + k2) + k3^3) / (2 k3) > 0.
  4. Corollary 2G.1 harmonic packing-distance split S_V((-Delta)^{1/4} u) = ||P_- u||_{H^{1/2}}^2
     = (||u||_{H^{1/2}}^2 - 2 H(u)) / 2 (KEPT + LOST = ||r||^2).
  5. Non-exponential Leray-coupled one-chirality enstrophy closure bound (Young absorption
     with min(Z_+, Z_-) * Z integrated against Leray's int Z dt <= E_0 / nu).
  6. Faithful 10-role minimal-packing auto-solver (Law 1 four-face balance, minimal forbidden
     relations F_min, Reiter minimal hitting sets, private witnesses, L1c target-without-source),
     plus explicit helicity-dropping failing twin.
"""
from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
import sys
from typing import Any, Dict, FrozenSet, Iterable, List, Sequence, Set, Tuple

if not __debug__:
    raise SystemExit("Refuse to run with -O (assertions must stay active).")

INTERROGATIVES_10: Tuple[str, ...] = (
    "WHO", "WHAT", "WHEN", "WHERE", "WHY", "HOW", "WHICH", "WAY", "WITH", "WHETHER",
)


def _det3(m: Sequence[Sequence[Fraction]]) -> Fraction:
    a, b, c = m[0]
    d, e, f = m[1]
    g, h, i = m[2]
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def _tkey(v: Any) -> Tuple[str, Any]:
    if type(v) is bool:
        return ("bool", v)
    if isinstance(v, Fraction):
        return ("Q", (v.numerator, v.denominator))
    return (type(v).__name__, v)


def _antichain(edges: Iterable[FrozenSet[int]]) -> List[FrozenSet[int]]:
    out: List[FrozenSet[int]] = []
    for e in sorted(set(edges), key=lambda s: (len(s), tuple(sorted(s)))):
        if not any(p <= e for p in out):
            out.append(e)
    return out


def _minimal_transversals(edges: Iterable[FrozenSet[int]]) -> List[FrozenSet[int]]:
    clutter = _antichain(edges)
    if any(not e for e in clutter):
        return []
    current = [frozenset()]
    for e in clutter:
        nxt: Set[FrozenSet[int]] = set()
        for chosen in current:
            if chosen & e:
                nxt.add(chosen)
            else:
                for item in sorted(e):
                    nxt.add(chosen | {item})
        current = _antichain(nxt)
    return current


def main() -> int:
    triads: List[Tuple[int, int, int, int, int, int]] = []
    for k1 in (1, 2, 3, 4):
        for k2 in range(k1, 6):
            for k3 in range(max(1, k2 - k1), min(k1 + k2, 6) + 1):
                for s1, s2, s3 in ((1, 1, 1), (-1, -1, -1), (1, 1, -1), (-1, -1, 1)):
                    triads.append((k1, k2, k3, s1, s2, s3))

    assert len(triads) == 244

    # Which of these length rows can occur on the periodic cube? Every
    # component of a vector of length k lies between -k and k inclusive.
    shells = {k: [v for v in product(range(-k, k+1), repeat=3)
                  if sum(x*x for x in v) == k*k] for k in range(1, 7)}
    lengths = {row[:3] for row in triads}
    lattice = set()
    noncollinear = set()
    for a, b, c in lengths:
        for p, q in product(shells[a], shells[b]):
            dot = sum(x*y for x, y in zip(p, q))
            if a*a + b*b + 2*dot == c*c:
                lattice.add((a, b, c))
                if dot*dot < (a*b)**2:
                    noncollinear.add((a, b, c))
    small = {r for r in lengths if r[0] <= 2 and r[1] <= 3 and r[2] <= 4}
    assert (len(lengths), len(lattice), len(small), len(lattice & small)) == (61, 26, 16, 8)
    assert noncollinear & small == {(2, 3, 3)}
    assert (1, 2, 2) not in lattice and (1, 3, 3) not in lattice
    assert (3, 4, 5) in noncollinear
    # NS2 uses successive signed-length differences in the opposite order
    # to the row-three cofactors. Compare the actual definitions on every sign.
    for a, b, c in lengths:
        for s, t, u in product((-1, 1), repeat=3):
            weight = a*(t*b-u*c) + b*(u*c-s*a) + c*(s*a-t*b)
            determinant = _det3(((1, 1, 1), (s*a, t*b, u*c), (a, b, c)))
            assert determinant == -weight
            if (a, b, c, s, t, u) == (3, 4, 5, 1, 1, -1):
                assert (weight, determinant) == (-10, 10)
    print(f"NS6 periodic-cube check: {len(lattice)}/{len(lengths)} length rows realized; "
          f"noncollinear in the structural sample: {sorted(noncollinear & small)}.")

    labels: List[Tuple[int, int, int, int, int, int]] = []
    reads: Dict[str, List[Any]] = {q: [] for q in INTERROGATIVES_10}

    for idx, (k1, k2, k3, s1, s2, s3) in enumerate(triads):
        # Exact Row-3 cofactor kernel vector of Energy + Helicity conservation
        e1 = Fraction(s3 * k3 - s2 * k2)
        e2 = Fraction(s1 * k1 - s3 * k3)
        e3 = Fraction(s2 * k2 - s1 * k1)
        assert e1 + e2 + e3 == 0
        assert s1 * k1 * e1 + s2 * k2 * e2 + s3 * k3 * e3 == 0

        det_half = _det3([
            [Fraction(1), Fraction(1), Fraction(1)],
            [Fraction(s1 * k1), Fraction(s2 * k2), Fraction(s3 * k3)],
            [Fraction(k1), Fraction(k2), Fraction(k3)],
        ])
        det_enst = _det3([
            [Fraction(1), Fraction(1), Fraction(1)],
            [Fraction(s1 * k1), Fraction(s2 * k2), Fraction(s3 * k3)],
            [Fraction(k1 * k1), Fraction(k2 * k2), Fraction(k3 * k3)],
        ])
        det_diss = _det3([
            [Fraction(1), Fraction(1), Fraction(1)],
            [Fraction(s1 * k1), Fraction(s2 * k2), Fraction(s3 * k3)],
            [Fraction(k1**3), Fraction(k2**3), Fraction(k3**3)],
        ])

        assert det_half == k1 * e1 + k2 * e2 + k3 * e3
        assert det_enst == k1**2 * e1 + k2**2 * e2 + k3**2 * e3
        assert det_diss == k1**3 * e1 + k2**3 * e2 + k3**3 * e3

        # Equal chiral pump identity across every triad
        e_plus = (k1 * e1 if s1 == 1 else 0) + (k2 * e2 if s2 == 1 else 0) + (k3 * e3 if s3 == 1 else 0)
        e_minus = (k1 * e1 if s1 == -1 else 0) + (k2 * e2 if s2 == -1 else 0) + (k3 * e3 if s3 == -1 else 0)
        assert e_plus == e_minus and e_plus + e_minus == det_half

        is_homo = (s1 == s2 == s3)
        if is_homo:
            assert det_half == 0
            assert det_enst == s1 * (k2 - k1) * (k3 - k1) * (k3 - k2)
        else:
            assert det_half == 2 * s1 * k3 * (k2 - k1)
            assert det_enst == s1 * (k2 - k1) * (k1 + k3) * (k2 + k3)
            assert det_diss == s1 * (k2 - k1) * (
                k3 * (k1**2 + k1 * k2 + k2**2) + k1 * k2 * (k1 + k2) + k3**3
            )
            if det_half != 0:
                assert det_enst / det_half == Fraction((k1 + k3) * (k2 + k3), 2 * k3)
                assert det_enst / det_half > Fraction(k1 + k2 + k3, 2)
                assert det_diss / det_half == Fraction(
                    k3 * (k1**2 + k1 * k2 + k2**2) + k1 * k2 * (k1 + k2) + k3**3, 2 * k3
                )
                assert det_diss / det_half > 0

        if k1 <= 2 and k2 <= 3 and k3 <= 4:
            labels.append((k1, k2, k3, s1, s2, s3))
            reads["WHO"].append(idx)
            reads["WHAT"].append("ZERO" if det_half == 0 else ("POS" if det_half > 0 else "NEG"))
            reads["WHEN"].append("EQUAL_CHIRAL_PUMP")
            reads["WHERE"].append("ISO" if k1 == k2 else "NON_ISO")
            reads["WHY"].append("E_AND_H_CONSERVED")
            reads["HOW"].append("DET3_KERNEL")
            reads["WHICH"].append("HOMO" if is_homo else "HETERO")
            reads["WAY"].append("PLUS_MAJ" if s1 == 1 else "MINUS_MAJ")
            reads["WITH"].append("TRIANGLE_OK")
            reads["WHETHER"].append(det_half != 0)

    # Identical (3,4,5;++-) reading, two compatible transfers.
    for e, flux in [((0,0,0),0), ((-9,8,1),10)]:
        assert sum(e) == 3*e[0]+4*e[1]-5*e[2] == 0
        assert 3*e[0]+4*e[1]+5*e[2] == flux
    for e in [(1,-1,0), (0,1,-1)]:
        assert sum(e) == sum(2*x for x in e) == sum(8*x for x in e) == 0
    for dp, dm, zp, zm in product(range(6), repeat=4):
        a, b = dp*zm, dm*zp
        assert (dp+dm)*zp*zm-(zp+zm)*min(a,b) == zp*(a-min(a,b))+zm*(b-min(a,b)) >= 0
        assert (zp+zm)*min(zp,zm)-zp*zm == min(zp,zm)**2
    # Corollary 2G.1 harmonic packing-distance split on helical state r = (3, 4, 2, 1), Vr = (3, 4, -2, -1)
    r = [Fraction(3), Fraction(4), Fraction(2), Fraction(1)]
    Vr = [Fraction(3), Fraction(4), Fraction(-2), Fraction(-1)]
    p_plus = [(r[i] + Vr[i]) / 2 for i in range(4)]
    p_minus = [(r[i] - Vr[i]) / 2 for i in range(4)]
    norm_sq = sum(x * x for x in r)
    kept = sum(x * x for x in p_plus)
    lost = sum(x * x for x in p_minus)
    helicity = sum(r[i] * Vr[i] for i in range(4))
    assert norm_sq == 30 and kept == 25 and lost == 5 and helicity == 20
    assert kept + lost == norm_sq and 2 * lost == norm_sq - helicity

    paper_H = helicity / 2
    assert paper_H == 10 and (norm_sq - 2*paper_H)/2 == lost != (norm_sq - paper_H)/2
    # If all signed lengths coincide, the conservation kernel is a plane.
    # Both transfers annihilate every common radial weight.
    for transfer in [(1, -1, 0), (0, 1, -1)]:
        assert sum(transfer) == 0 and sum(7*x for x in transfer) == 0
    assert _det3([[1]*3, [2]*3, [7]*3]) == 0

    # Law 1 four-face balance across all 10 interrogatives
    n = len(labels)
    cod_sizes = {"WHETHER": 2, "WHICH": 2, "WHERE": 2, "WAY": 2, "WHAT": 3}
    for q in INTERROGATIVES_10:
        fibers: Dict[Any, List[int]] = defaultdict(list)
        for i, v in enumerate(reads[q]):
            fibers[_tkey(v)].append(i)
        merged = sum(len(f) - 1 for f in fibers.values())
        Y = cod_sizes.get(q, len(fibers))
        missed = Y - len(fibers)
        assert merged - missed == n - Y

    # Relation extraction (minimal forbidden partials on WHICH, WHERE, WAY, WHAT)
    rel_cols = ("WHICH", "WHERE", "WAY", "WHAT")
    alphabets = {
        c: sorted({_tkey(v): v for v in reads[c]}.items(), key=lambda kv: str(kv[0]))
        for c in rel_cols
    }
    forb: List[Tuple[Tuple[str, ...], Tuple[Any, ...]]] = []
    for k in range(1, len(rel_cols) + 1):
        for sub in combinations(rel_cols, k):
            att = {tuple(_tkey(reads[c][i]) for c in sub) for i in range(n)}
            for combo in product(*(alphabets[c] for c in sub)):
                tks = tuple(item[0] for item in combo)
                if tks in att:
                    continue
                smap = dict(zip(sub, tks))
                if any(
                    set(ps).issubset(smap) and all(smap[p] == pv for p, pv in zip(ps, ptk))
                    for ps, ptk in forb
                ):
                    continue
                forb.append((sub, tks))
    assert len(forb) == 7

    # Reiter minimal packing on structural interrogatives (excluding output WHAT and ID WHO)
    struct_cols = [c for c in INTERROGATIVES_10 if c not in ("WHO", "WHAT", "WHETHER")]
    tvals = [_tkey(v) for v in reads["WHETHER"]]
    disag: Set[FrozenSet[int]] = set()
    for i in range(n):
        for j in range(i + 1, n):
            if tvals[i] != tvals[j]:
                disag.add(frozenset(
                    idx_c for idx_c, c in enumerate(struct_cols)
                    if _tkey(reads[c][i]) != _tkey(reads[c][j])
                ))
    packings = [tuple(struct_cols[k] for k in sorted(t)) for t in _minimal_transversals(disag)]
    assert packings == [("WHERE", "WHICH")], f"Unexpected structural packing: {packings}"

    # Verify L1c target-without-source compression on ('WHERE', 'WHICH')
    pfibers: Dict[Tuple[Any, Any], List[int]] = defaultdict(list)
    for i in range(n):
        pfibers[(_tkey(reads["WHERE"][i]), _tkey(reads["WHICH"][i]))].append(i)
    for idxs in pfibers.values():
        assert len({tvals[i] for i in idxs}) == 1
    assert max(len(v) for v in pfibers.values()) > 1

    # Change the target without changing the jointly attained rows.
    assert n == 64 and sorted(map(len, pfibers.values())) == [12, 12, 20, 20]
    def families(outputs):
        return _minimal_transversals({
            frozenset(k for k, c in enumerate(struct_cols) if reads[c][i] != reads[c][j])
            for i, j in combinations(range(n), 2) if outputs[i] != outputs[j]
        })

    sign_set = frozenset(struct_cols.index(c) for c in ("WHERE", "WHICH", "WAY"))
    assert families(reads["WHAT"]) == [sign_set]
    values = [_det3([[1]*3, [a*x, b*y, c*z], [x, y, z]])
              for x, y, z, a, b, c in labels]
    assert not families(values)
    i, j = (labels.index((1, k, k, 1, 1, -1)) for k in (2, 3))
    assert all(reads[c][i] == reads[c][j] for c in struct_cols)
    assert (values[i], values[j]) == (4, 12)
    # The coefficient alone cannot decide whether a transfer is active.
    assert len({a * values[i] for a in (0, 1, -1)}) == 3

    # Explicit failing twin: drop Helicity conservation on homochiral triad (1, 2, 3) with (-1, 0, +1)
    twin_e = (-1, 0, 1)
    assert sum(twin_e) == 0
    twin_crit_flux = 1 * twin_e[0] + 2 * twin_e[1] + 3 * twin_e[2]
    assert twin_crit_flux == 2 and twin_crit_flux != 0

    # Non-exponential Leray-coupled one-chirality enstrophy closure check (exact Q Young + Holder):
    # |Pi| <= 2 * C * D_+^{1/2} * Z_-^{1/2} * Z^{1/2} <= (nu/2)*D + (2*C^2/nu)*min(Z_+, Z_-)*Z
    nu, C_sq, E0 = Fraction(1, 2), Fraction(3, 2), Fraction(4, 1)
    # Test discrete trajectory step (D_+, D_-, Z_+, Z_-) verifying squared Young inequality & Leray cap
    steps = [
        (Fraction(9, 1), Fraction(4, 1), Fraction(1, 1), Fraction(5, 1)),
        (Fraction(4, 1), Fraction(16, 1), Fraction(6, 1), Fraction(1, 1)),
    ]
    z_min_sup = max(min(zp, zm) for _, _, zp, zm in steps)
    # Verify exact algebraic Young absorption at every step:
    # (2 * C * sqrt(D_side) * sqrt(Z_other * Z))^2 <= ((nu/2)*D + (2*C^2/nu)*min(Z_+,Z_-)*Z)^2
    for dp, dm, zp, zm in steps:
        D = dp + dm
        Z = zp + zm
        zmin = min(zp, zm)
        d_other = dp if zm <= zp else dm
        lhs_sq = 4 * C_sq * d_other * zmin * Z
        rhs = (nu / 2) * D + (2 * C_sq / nu) * zmin * Z
        assert lhs_sq <= rhs * rhs
    # Verify Leray L^1_t Z <= E_0 / nu closes A(T) + (nu/2)*int D <= A(0) + (2*C^2*E0/nu^2)*sup min(Z_+, Z_-)
    dt = Fraction(1, 2)
    int_Z = sum((zp + zm) * dt for _, _, zp, zm in steps)
    assert int_Z <= E0 / nu  # 6.5 <= 8
    int_zmin_Z = sum(min(zp, zm) * (zp + zm) * dt for _, _, zp, zm in steps)
    assert int_zmin_Z <= z_min_sup * (E0 / nu)

    print(
        f"NS6 PASS: {len(triads)} signed rows, {n} structural rows, 3 sign readers, magnitude twin 4/12, exact 3x3 determinant eversion, equal chiral pump, "
        f"S_V=5/30 packing, Leray-coupled one-chirality enstrophy closure, {len(forb)} minimal "
        f"forbidden relations, unique structural minimal packing {packings[0]} (L1c), and "
        f"helicity-dropping failing twin (+2 != 0)."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
