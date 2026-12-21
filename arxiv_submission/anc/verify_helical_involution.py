#!/usr/bin/env python3
"""Check the helical identities and examples used in the periodic fluid paper.

NS1 and NS2 evaluate the Lamb-vector and triad identities on integer inputs.
NS3 encloses the critical flux for thickened frequency packets with Arb.
NS4 compares energy and helicity budgets on two numerical trajectories.
NS5 checks the exponent identities on selected triads and the complementary
projection term for real and complex matrices. The paper gives the general proofs.
"""
from __future__ import annotations

if not __debug__:
    raise SystemExit("Refuse optimized Python: all checks must remain active.")


from fractions import Fraction
import math
import sys


def vec_add(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def vec_sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def vec_dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def vec_cross(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def check_ns1_exact_lamb_helical():
    """NS1: Exact rational Lamb-vector factorization and failing twin."""
    samples = [
        ((3, -2, 5), (-1, 4, 2), (7, 1, -3)),
        ((0, 5, -1), (2, -3, 4), (-2, 6, 1)),
        ((11, 7, -13), (-5, 9, 3), (4, -8, 15)),
    ]
    for wp, wm, u in samples:
        omega = vec_add(wp, wm)
        lam_u = vec_sub(wp, wm)
        lhs = vec_dot(lam_u, vec_cross(omega, u))
        rhs = 2 * vec_dot(vec_cross(wp, wm), u)
        hel = vec_dot(omega, vec_cross(omega, u))
        assert lhs == rhs, f"NS1 Lamb identity failed: {lhs} != {rhs}"
        assert hel == 0, f"NS1 helicity flux failed: {hel} != 0"

    # Failing twin: drop the minus sign in Lambda u = omega_+ - omega_- (using omega_+ + omega_-)
    wp, wm, u = samples[0]
    twin_lhs = vec_dot(vec_add(wp, wm), vec_cross(vec_add(wp, wm), u))
    twin_rhs = 2 * vec_dot(vec_cross(wp, wm), u)
    # The first signed determinant is (-24,-11,10) dot (7,1,-3).
    # Reversing the cross product everywhere would preserve the identity.
    assert twin_lhs == 0 and twin_rhs == -418, "NS1 orientation or failing twin is wrong"
    return f"NS1 PASS: exact Lamb-helical factorization ({len(samples)} exact Z^3 triples, failing twin rejected)"


def check_ns2_waleffe_exact_pythagorean_triad():
    """NS2: Exact integer Waleffe symbol on Pythagorean triad (3, 4, 5)."""
    k, p, q = 3, 4, 5  # |(3,0,0)|=3, |(0,4,0)|=4, |(-3,-4,0)|=5
    table = {}
    for sk in (1, -1):
        for sp in (1, -1):
            for sq in (1, -1):
                W = k * (sp * p - sq * q) + p * (sq * q - sk * k) + q * (sk * k - sp * p)
                table[(sk, sp, sq)] = W
    # Homochiral vanishing:
    assert table[(1, 1, 1)] == 0
    assert table[(-1, -1, -1)] == 0
    # Exact heterochiral factorizations W(+,+,-) = 2*q*(k-p) = -10, etc.
    assert table[(1, 1, -1)] == 2 * q * (k - p) == -10
    assert table[(-1, -1, 1)] == 2 * q * (p - k) == 10
    assert table[(1, -1, 1)] == 2 * p * (q - k) == 16
    assert table[(-1, 1, -1)] == 2 * p * (k - q) == -16
    assert table[(-1, 1, 1)] == 2 * k * (p - q) == -6
    assert table[(1, -1, -1)] == 2 * k * (q - p) == 6
    # Triangle bound |W(+,+,-)| <= 2*q^2:
    assert abs(table[(1, 1, -1)]) <= 2 * q * q

    # Replacing each signed length difference with a sum removes its cancellation.
    W_twin = k * (p + q) + p * (q + k) + q * (k + p)
    assert W_twin == 2 * (k * p + p * q + q * k) == 94 != 0
    return "NS2 PASS: exact (3,4,5) Waleffe symbol (homochiral=0, heterochiral={±6,±10,±16}, unsigned twin=94)"


def check_ns3_thickened_cubes_arb():
    """NS3: Rigorous Arb interval certification of thickened 6-mode cubes (d=1/100)."""
    from flint import acb, arb

    # The two positive-frequency boxes determine the third frequency c = a+b.
    # The proof counts only pairs whose sum also lies in the third packet.
    d = arb(1) / arb(100)
    box = arb(0).union(d).union(-d)  # [-d, d]
    a = [arb(3) + box, box, box]
    b = [box, arb(4) + box, box]
    c = [a[i] + b[i] for i in range(3)]

    def proj(k, v):
        k2 = k[0] * k[0] + k[1] * k[1] + k[2] * k[2]
        kv = k[0] * v[0] + k[1] * v[1] + k[2] * v[2]
        return [v[i] - (kv / k2) * k[i] for i in range(3)]

    def dot3(u, v):
        return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]

    def norm3(u):
        return arb(dot3(u, u)).sqrt()

    e2 = [arb(0), arb(1), arb(0)]
    e3 = [arb(0), arb(0), arb(1)]
    ua = proj(a, e2)
    ub = proj(b, e3)
    uc = proj(c, e3)

    def paired_flux(wavevectors, polarizations, phases):
        """Sum the six ordered advection terms and their conjugate partners."""
        from itertools import permutations

        energy = arb(0)
        critical = arb(0)
        transfers = [arb(0) for _ in wavevectors]
        # The zero-sum triple is (a,b,-c). A negative Fourier coefficient
        # is the conjugate of its positive-frequency coefficient.
        for direction in (1, -1):
            modes = []
            for k, pol, phase, sign in zip(wavevectors, polarizations, phases, (1, 1, -1)):
                orientation = direction * sign
                modes.append(([orientation * v for v in k], pol,
                              phase if orientation == 1 else phase.conjugate()))
            for i, j, k in permutations(range(3)):
                advector, differentiated, tested = modes[i], modes[j], modes[k]
                _, ux, px = advector
                ky, uy, py = differentiated
                kz, uz, pz = tested
                # Negative modes carry the conjugate phase. Keep the real
                # component in interval arithmetic when the phase is an acb.
                coefficient = (1j * px * py * pz).real
                term = coefficient * dot3(ux, ky) * dot3(uy, uz)
                transfers[k] += term
                energy += term
                critical += norm3(kz) * term
        return energy, critical, tuple(transfers)

    center = ((3, 0, 0), (0, 4, 0), (3, 4, 0))
    center_vectors = (e2, e3, e3)
    boxes, packet_vectors = (a, b, c), (ua, ub, uc)
    center_energy, center_flux, modes = paired_flux(center, center_vectors, (1, 1, 1j))
    assert center_energy == 0 and center_flux == 8 and modes == (0, -8, 8)

    # At c=a+b a spatial translation multiplies the three coefficients
    # by chi_a, chi_b, chi_a*chi_b. Their relative phase is unchanged.
    z = acb(3, 4) / 5
    for phases in ((1, 1, z), (1j, -1, -1j * z)):
        _, middle, transfers = paired_flux(center, center_vectors, phases)
        for actual, expected in zip((middle, *transfers), (32, 0, -32, 32)):
            assert (5 * actual).contains(expected) and (5 * actual).rad() < 1e-10
        _, thickened, _ = paired_flux(boxes, packet_vectors, phases)
        assert thickened > arb(24) / 5
    _, aligned, _ = paired_flux(boxes, packet_vectors, (1j, -1, -1j))
    assert aligned == 0

    # Same (2,3,3) lattice triad, same modal energies and phases. Moving
    # the in-plane polarization changes which frequencies exchange energy.
    waves = ((2, 0, 0), (-1, 2, 2), (1, 2, 2))
    normal = (0, 1, -1)
    equal_lengths = ((0, 1, 1), (0, 3, -3), normal)
    unequal_lengths = (normal, (4, 1, 1), normal)
    for vectors, expected in ((equal_lengths, (0, -48, 48)), (unequal_lengths, (-32, 0, 32))):
        assert [dot3(v, v) for v in vectors] == [2, 18, 2]
        assert all(dot3(w, v) == 0 for w, v in zip(waves, vectors))
        for phases, scale in (((1, 1, 1j), 1), ((1, 1, -1j), -1), ((1, 1, 1), 0)):
            energy, critical, modes = paired_flux(waves, vectors, phases)
            assert modes == tuple(scale*x for x in expected)
            assert energy == 0 and critical == scale * dot3((2, 3, 3), expected)

    energy, flux, _ = paired_flux(boxes, packet_vectors, (1, 1, 1j))
    odd_energy, odd_flux, _ = paired_flux(boxes, packet_vectors, (1j, 1j, 1j))
    _, reversed_flux, _ = paired_flux(boxes, packet_vectors, (-1j, -1j, -1j))
    _, real_flux, _ = paired_flux(boxes, packet_vectors, (1, 1, 1))
    assert flux > 6 and odd_flux < -6 and reversed_flux > 6
    assert real_flux == 0
    # Exact energy cancellation uses k·u_k = 0. Independent interval
    # operations may widen a zero, so only containment is asserted here.
    assert energy.contains(0) and odd_energy.contains(0)
    return (f"NS3 PASS: center flux 8; packet bounds {flux}, {odd_flux}, {reversed_flux}; "
            "4/5 phase factor: center 32/5, packets above 24/5; aligned phases give zero")


def check_ns4_galerkin_helical_budgets():
    """Compare the Galerkin helical budgets with an energy-preserving cubic perturbation."""
    import numpy as np

    N = 12
    ks = np.fft.fftfreq(N) * N
    KX, KY, KZ = np.meshgrid(ks, ks, ks, indexing="ij")
    K2 = KX**2 + KY**2 + KZ**2
    K1 = np.sqrt(K2)
    dealias = (np.abs(KX) <= 3) & (np.abs(KY) <= 3) & (np.abs(KZ) <= 3) & (K2 > 0)
    inv_k2 = np.where(K2 > 0, 1.0 / np.where(K2 > 0, K2, 1.0), 0.0)
    inv_k1 = np.where(K1 > 0, 1.0 / np.where(K1 > 0, K1, 1.0), 0.0)

    def leray(f_hat):
        out = f_hat * dealias[..., None]
        kf = KX * out[..., 0] + KY * out[..., 1] + KZ * out[..., 2]
        out[..., 0] -= KX * kf * inv_k2
        out[..., 1] -= KY * kf * inv_k2
        out[..., 2] -= KZ * kf * inv_k2
        return out

    def curl_hat(u_hat):
        w = np.zeros_like(u_hat)
        w[..., 0] = 1j * (KY * u_hat[..., 2] - KZ * u_hat[..., 1])
        w[..., 1] = 1j * (KZ * u_hat[..., 0] - KX * u_hat[..., 2])
        w[..., 2] = 1j * (KX * u_hat[..., 1] - KY * u_hat[..., 0])
        return w

    def chiral_split(u_hat):
        Vu = curl_hat(u_hat) * inv_k1[..., None]
        return 0.5 * (u_hat + Vu), 0.5 * (u_hat - Vu)

    def stats(u_hat):
        up, um = chiral_split(u_hat)
        E = 0.5 * float(np.sum(np.abs(u_hat)**2))
        Ap = 0.5 * float(np.sum(K1[..., None] * np.abs(up)**2))
        Am = 0.5 * float(np.sum(K1[..., None] * np.abs(um)**2))
        Dp = float(np.sum((K1**3)[..., None] * np.abs(up)**2))
        Dm = float(np.sum((K1**3)[..., None] * np.abs(um)**2))
        return E, Ap, Am, Dp, Dm

    def rhs_true(u_hat, nu):
        w_hat = curl_hat(u_hat)
        u_p = np.stack([np.fft.ifftn(u_hat[..., c]).real * (N**3) for c in range(3)], axis=-1)
        w_p = np.stack([np.fft.ifftn(w_hat[..., c]).real * (N**3) for c in range(3)], axis=-1)
        uxw = np.cross(u_p, w_p)
        nl = np.stack([np.fft.fftn(uxw[..., c]) / (N**3) for c in range(3)], axis=-1)
        return leray(nl) - nu * K2[..., None] * u_hat

    def rhs_helicity_breaking_twin(u_hat, nu, strength=2.0):
        """Add a cubic perturbation whose energy pairing vanishes."""
        base = rhs_true(u_hat, nu)
        up, um = chiral_split(u_hat)
        # Orthogonality makes the two energy contributions equal and
        # opposite. In the helicity pairing the minus sector changes sign,
        # so both contributions have the sign of strength when both sectors are occupied.
        nup2 = float(np.sum(np.abs(up)**2))
        num2 = float(np.sum(np.abs(um)**2))
        skew = strength * (num2 * up - nup2 * um)
        return base + skew

    # Construct non-zero-helicity initial datum (asymmetric chiral mix so H(0) != 0)
    u0 = np.zeros((N, N, N, 3), dtype=complex)
    def set_m(k, v):
        kx, ky, kz = k
        u0[kx % N, ky % N, kz % N] = v
        u0[(-kx) % N, (-ky) % N, (-kz) % N] = np.conj(v)
    set_m((1, 0, 0), np.array([0.0, 1.0, 1.0j]))   # pure + helicity on (1,0,0)!
    set_m((0, 2, 0), np.array([1.0, 0.0, 0.5j]))   # mixed helicity on (0,2,0)
    set_m((1, 2, 0), np.array([0.0, 0.0, 0.8]))    # mixed helicity on (1,2,0)
    planar = leray(u0)
    # For k=(1,0,0), i k cross (0,1,i) = (0,1,i). Its conjugate
    # at -k has the same curl eigenvalue; spatial parity exchanges sectors.
    plus, minus = chiral_split(planar)
    for idx in ((1, 0, 0), (-1, 0, 0)):
        assert np.array_equal(plus[idx], planar[idx]) and not np.any(minus[idx])
    parity_plus, parity_minus = chiral_split(-planar.conj())
    assert np.allclose(parity_plus, -minus.conj(), rtol=0, atol=1e-15)
    assert np.allclose(parity_minus, -plus.conj(), rtol=0, atol=1e-15)
    set_m((0, 0, 1), np.array([1.0, 0.0, 0.0]))
    spatial = leray(u0)

    nu = 0.03
    # The exact shear in Theorem 2 has two conjugate modes at k_z = ±1.
    wave = np.zeros_like(u0)
    wave[0, 0, 1] = (0.5, 0.5j, 0)
    wave[0, 0, -1] = wave[0, 0, 1].conj()
    assert np.allclose(rhs_true(wave, nu), -nu * wave, rtol=0, atol=1e-14)
    _, initial_plus, initial_minus, dp, dm = stats(wave)
    _, half_plus, half_minus, _, _ = stats(wave / 2)
    # At exp(-nu*t)=1/2 the viscous integral adds (1-1/4)*D(0)/2.
    assert initial_plus > 0 and half_plus + 3 * dp / 8 == initial_plus
    assert initial_minus == half_minus == dm == 0
    dt = 0.002
    steps = 100

    def surplus_rate(u, strength):
        if strength == 0:
            return 0.0
        up, um = chiral_split(u)
        p, m = np.abs(up)**2, np.abs(um)**2
        # Pair the perturbation with each weighted sector. The minus sign
        # in helicity reverses its sign again for the negative sector.
        return strength * (m.sum() * (K1[..., None]*p).sum() +
                           p.sum() * (K1[..., None]*m).sum())

    def run_sim(rhs_fn, initial, strength=0.0):
        u = initial / np.linalg.norm(initial)
        E0, Ap0, Am0, _, _ = stats(u)
        H0 = Ap0 - Am0
        int_Dp = 0.0
        int_Dm = 0.0
        int_en = 0.0
        predicted_surplus = 0.0
        rate = surplus_rate(u, strength)
        for _ in range(steps):
            _, _, _, Dp1, Dm1 = stats(u)
            en1 = float(np.sum(K2[..., None] * np.abs(u)**2))
            k1 = rhs_fn(u, nu)
            k2 = rhs_fn(u + 0.5 * dt * k1, nu)
            k3 = rhs_fn(u + 0.5 * dt * k2, nu)
            k4 = rhs_fn(u + dt * k3, nu)
            u = u + (dt / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)
            _, _, _, Dp2, Dm2 = stats(u)
            en2 = float(np.sum(K2[..., None] * np.abs(u)**2))
            int_Dp += 0.5 * (Dp1 + Dp2) * dt
            int_Dm += 0.5 * (Dm1 + Dm2) * dt
            int_en += 0.5 * (en1 + en2) * dt
            next_rate = surplus_rate(u, strength)
            predicted_surplus += 0.5 * (rate + next_rate) * dt
            rate = next_rate
        ET, ApT, AmT, _, _ = stats(u)
        energy_defect = abs((ET + nu * int_en) - E0)
        chiral_defect = (ApT + nu * int_Dp) - (H0 + AmT + nu * int_Dm)
        assert abs(chiral_defect - predicted_surplus) < 1e-5, (chiral_defect, predicted_surplus)
        return energy_defect, chiral_defect, np.linalg.norm(u[1, 0, 1])

    reports = []
    for name, initial in (("planar", planar), ("spatial", spatial)):
        assert np.linalg.norm(initial[1, 0, 1]) == 0
        e_true, c_true, mixed_mode = run_sim(rhs_true, initial)
        e_twin, c_twin, _ = run_sim(rhs_helicity_breaking_twin, initial, 2.0)
        e_reverse, c_reverse, _ = run_sim(
            lambda u, viscosity: rhs_helicity_breaking_twin(u, viscosity, -2.0), initial, -2.0)
        assert e_reverse < 1e-5 and c_reverse < -0.1, (e_reverse, c_reverse)
        assert e_true < 1e-6 and abs(c_true) < 1e-6, f"{name} balance: E={e_true}, C={c_true}"
        assert e_twin < 1e-5 and c_twin > 0.1, f"{name} control: E={e_twin}, C={c_twin}"
        # Plane-supported modes cannot produce a nonzero vertical frequency.
        # With the vertical wave present, the same empty mode receives transfer.
        if name == "planar":
            assert mixed_mode < 1e-12, f"Unexpected out-of-plane transfer: {mixed_mode}"
        else:
            assert mixed_mode > 1e-3, f"Missing transfer into (1,0,1): {mixed_mode}"
        reports.append(f"{name}: surplus defect {c_true:.2e}, signed controls {c_twin:.4f}/{c_reverse:.4f}, "
                       f"|(1,0,1)| {mixed_mode:.5f}")
    return "NS4 PASS: " + " / ".join(reports)


def check_ns5_all_exponent_vandermonde_and_excursion():
    """NS5: All-exponent Vandermonde uniqueness (s=1/2 vs s=1), heterochiral sign-lock,
    isosceles annihilation, and Face-IV chiral complementary-excursion commutator."""
    import numpy as np

    triads = [(3, 4, 5), (5, 7, 10), (7, 9, 13), (2, 5, 6)]

    def W(x, y, z, s2, sk, sp, sq):
        return (x**s2) * (sp * y - sq * z) + (y**s2) * (sq * z - sk * x) + (z**s2) * (sk * x - sp * y)

    for x, y, z in triads:
        # Homochiral vanishes at 2s in {0, 1} and is strictly nonzero at 2s >= 2:
        assert W(x, y, z, 0, 1, 1, 1) == 0
        assert W(x, y, z, 1, 1, 1, 1) == 0
        w1_hom = W(x, y, z, 2, 1, 1, 1)
        assert w1_hom == -(x - y) * (y - z) * (z - x) != 0
        # Heterochiral (+,+,-) exact factorization & strict sign-lock W_1 / W_{1/2} = (x+z)(y+z)/(2z) > 0:
        w_half = W(x, y, z, 1, 1, 1, -1)
        w_one = W(x, y, z, 2, 1, 1, -1)
        assert w_half == 2 * z * (x - y)
        assert w_one == (x - y) * (x + z) * (y + z)
        assert Fraction(w_one, w_half) == Fraction((x + z) * (y + z), 2 * z) > 0

    # When x=y and the first two signs agree the first two terms cancel;
    # exercise that identity at seven integer values of the exponent 2s.
    for s2 in range(7):
        assert W(5, 5, 8, s2, 1, 1, -1) == 0
    # The same Fourier triad (4,3,0), (4,-3,0), (-8,0,0) has a
    # different transfer when the negative sign is on a length-five mode.
    assert W(5, 5, 8, 1, 1, -1, 1) == 30
    assert W(5, 5, 8, 2, 1, -1, 1) == 390

    # Face IV Law 2: chiral complementary excursion P_+[B,A]P_+ = [P_+BP_+, P_+AP_+] + P_+BP_-AP_+ - P_+AP_-BP_+
    P = np.diag([1, 1, 0, 0])
    Q = np.eye(4, dtype=int) - P
    A = np.array([[2, 0, 1, 0], [0, 3, 0, 1], [1, 0, 5, 0], [0, 1, 0, 7]], dtype=int)
    B = np.array([[4, 0, 0, 1], [0, 1, 2, 0], [0, 1, 3, 0], [3, 0, 0, 2]], dtype=int)
    lhs = P @ (B @ A - A @ B) @ P
    diag_comm = (P @ B @ P) @ (P @ A @ P) - (P @ A @ P) @ (P @ B @ P)
    excursion = P @ B @ Q @ A @ P - P @ A @ Q @ B @ P
    assert np.array_equal(lhs, diag_comm + excursion)
    # Failing twin: diagonal-only commuting blocks ([P_+BP_+, P_+AP_+] = 0) miss nonzero cross-chiral excursion!
    assert np.array_equal(diag_comm, np.zeros((4, 4), dtype=int))
    assert not np.array_equal(excursion, np.zeros((4, 4), dtype=int))
    # The theorem's rank-one example: A takes the positive basis vector
    # to a unit vector in the negative sector. Changing its phase leaves
    # the return through A* unchanged. A plain transpose loses that property.
    positive = np.diag([1, 0])
    for phase in (1, 1j, -1j):
        forward = np.array([[0, 0], [phase, 0]])
        adjoint = forward.conj().T
        returned = positive @ (adjoint @ forward - forward @ adjoint) @ positive
        assert np.array_equal(returned, positive)
        transpose = forward.T
        transpose_return = positive @ (transpose @ forward - forward @ transpose) @ positive
        assert np.array_equal(transpose_return, phase**2 * positive)
    return ("NS5 PASS: four distinct-length triads at 2s=0,1,2; mixed-sign ratios at s=1/2 and 1; "
            "same lengths (5,5,8): (++-) vanishes and (+-+) gives 30 and 390; nonzero cross terms with commuting diagonal blocks; "
            "adjoint returns the positive projector at phases 1, i and -i")


def main() -> int:
    expected = {"NS1", "NS2", "NS3", "NS4", "NS5"}
    observed = set()
    results = [
        check_ns1_exact_lamb_helical(),
        check_ns2_waleffe_exact_pythagorean_triad(),
        check_ns3_thickened_cubes_arb(),
        check_ns4_galerkin_helical_budgets(),
        check_ns5_all_exponent_vandermonde_and_excursion(),
    ]
    for report in results:
        if not isinstance(report, str):
            raise ValueError("missing verification report")
        case, marker, detail = report.partition(" PASS: ")
        if not marker or not detail.strip() or case not in expected or case in observed:
            raise ValueError(f"unexpected or duplicate report: {report!r}")
        observed.add(case)
        print(report)
    if observed != expected:
        raise ValueError(f"missing checks: {sorted(expected - observed)}")
    print(f"ALL NAVIER-STOKES HELICAL INVOLUTION CHECKS PASSED ({len(observed)}/{len(expected)}).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
