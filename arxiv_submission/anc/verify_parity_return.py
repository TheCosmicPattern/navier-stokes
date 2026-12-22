#!/usr/bin/env python3
"""Finite checks for the parity return, transfer masks, moment construction and spatial increments."""
from fractions import Fraction as Q
from itertools import product
from math import isqrt, prod

if not __debug__:
    raise SystemExit("Refuse optimized Python: all checks must remain active.")


def dot(a, b):
    if len(a) != len(b):
        raise ValueError("Dot product requires matching coordinate counts")
    return sum(x*y for x, y in zip(a, b))


def negative(a):
    return tuple(-i for i in a)


def magnitude(k):
    n = isqrt(dot(k, k))
    assert n*n == dot(k, k)
    return n


def dissipation(field):
    """Sum |k|^3 times the squared norm of each Fourier coefficient."""
    return sum(magnitude(k)**3 * sum(Q(c.real)**2 + Q(c.imag)**2 for c in row)
               for k, row in field.items())


def real_field(u):
    """Complete the Fourier coefficients of a real field at opposite frequencies."""
    field = dict(u)
    for k, coefficient in u.items():
        opposite = negative(k)
        expected = tuple(c.conjugate() for c in coefficient)
        if opposite in u and tuple(u[opposite]) != expected:
            raise ValueError(f"Fourier coefficients at {k} and {opposite} must be conjugates")
        field[opposite] = expected
    return field


def transfers(u):
    """Sum of the original advection pairing and its skew-symmetrization."""
    direct = grouped = marked = 0
    records = []
    for p, q in product(u, repeat=2):
        k = tuple(-i-j for i, j in zip(p, q))
        if k not in u:
            continue
        assert dot(u[p], p) == 0
        term = (1j*dot(u[p], q)*dot(u[q], u[k])).real
        assert term.is_integer() and abs(term) < 2**40
        direct += magnitude(k)*int(term)
        weight = Q(magnitude(k)-magnitude(q), 2)
        grouped += weight*int(term)
        # In centered coordinates v is imaginary and w is real.
        for tags in product([0, 1], repeat=3):
            f, g, h = [tuple(1j*c.imag if tag else c.real for c in u[j])
                       for j, tag in zip((p, q, k), tags)]
            t = (1j*dot(f, q)*dot(g, h)).real
            assert t.is_integer()
            value = weight*int(t)
            assert not value or sum(tags) % 2 == 1
            if value:
                records.append(((p, q, k), tags, value))
            marked += value
    assert direct == grouped == marked
    return direct, records


def check_parity():
    # Integer coefficients and quarter-period translations keep every operation exact.
    base = {(3, 0, 0): (0, 1, 0), (0, 4, 0): (0, 0, 1), (3, 4, 0): (0, 0, -1j)}
    full = real_field(base)
    assert full[(-3, -4, 0)] == (0, 0, 1j) and real_field(full) == full
    zero = (0, 0, 0)
    assert real_field({zero: (1, 2, 3)}) == {zero: (1, 2, 3)}
    for invalid in ({**full, (-3, -4, 0): (0, 0, -1j)}, {zero: (0, 0, 1j)}):
        try:
            real_field(invalid)
        except ValueError as exc:
            assert "must be conjugates" in str(exc)
        else:
            raise AssertionError("Accepted coefficients that cannot describe a real field")
    assert transfers(real_field(base))[0] == -8
    charges = {}
    for a, b in product(range(4), repeat=2):
        u = real_field({k: tuple(c*(1j)**((a*k[0]+b*k[1]) % 4) for c in f)
                        for k, f in base.items()})
        value, records = transfers(u)
        assert value == -8
        charges[a, b] = sum(magnitude(k)**3*sum(int(c.imag)**2 for c in u[k]) for k in u)
        assert all(any(tags) for _, tags, t in records if t < 0)
    assert set(charges.values()) == {2*125, 2*27}
    # Removing the even inputs deletes growth although the odd field is unchanged.
    v = {k: tuple(1j*c.imag for c in f) for k, f in real_field(base).items()}
    assert transfers(v)[0] == 0
    # The curl of the even-field forcing is nonzero on the (1,2,0) mode.
    p, q = (0, 2, 0), (1, 0, 0)
    f, g = (1, 0, 0), (0, 1, 0)
    adv = tuple(dot(f, q)*y + dot(g, p)*x for x, y in zip(f, g))
    assert (2*adv[0] - adv[1])*Q(1, 4) == Q(3, 4)
    return charges


def shifted_cubic(u, shifts):
    """Integrate over x first. Retain every h-frequency of (f.g)w."""
    modes = {}
    for p, q in product(u, repeat=2):
        k = tuple(-i-j for i, j in zip(p, q))
        if k not in u:
            continue
        coeff = dot(u[p], u[q])
        for (a, i), (b, j), (c, l) in product(*(s.items() for s in shifts)):
            freq = tuple(a*x+b*y+c*z for x,y,z in zip(p,q,k))
            row = modes.setdefault(freq, [0, 0, 0])
            for m, component in enumerate(u[k]):
                row[m] += i*j*l*coeff*component
    return {k: tuple(v) for k, v in modes.items() if any(v)}


def cubic_return(u):
    d = {-1: 1, 0: -2, 1: 1}
    v = {-1: -1, 1: 1}
    a = {0: -1, 1: 1}
    first = shifted_cubic(u, (d,d,v))
    cross = shifted_cubic(u, (v,d,d))
    F = shifted_cubic(u, (a,a,a))
    doubled = {tuple(2*i for i in k): row for k,row in F.items()}
    zero = (0,0,0)
    signed = 0
    # Integral of n.C/r^5 equals one fourth the integral of div C/r^4.
    # div C(0)=0 removes the constant, giving the |k| multiplier.
    divergence = 0
    for k in first.keys() | cross.keys() | F.keys() | doubled.keys():
        C = tuple(x+2*y for x,y in zip(first.get(k,zero), cross.get(k,zero)))
        assert C == tuple(8*x-y for x,y in zip(F.get(k,zero), doubled.get(k,zero)))
        coeff = 1j*dot(k,C)
        assert coeff.imag == 0 and abs(coeff) < 2**40 and coeff.real.is_integer()
        if coeff:
            divergence += int(coeff.real)
            signed += magnitude(k)*int(coeff.real)
    assert divergence == 0
    return Q(signed,16)


def check_increments():
    base = {(3, 0, 0): (0, 1, 0), (0, 4, 0): (0, 0, 1), (3, 4, 0): (0, 0, -1j)}
    verified = set()
    for scale, phase, sign in product((1,2,5), (1,1j,-1,-1j), (-1,1)):
        u = real_field({tuple(scale*i for i in k):
                        tuple(sign*c*phase**(k[0]+k[1]) for c in row)
                        for k,row in base.items()})
        assert cubic_return(u) == -transfers(u)[0] == 8*sign*scale**2
        D = dissipation(u)
        assert D == 432*scale**3
        assert cubic_return(u)-Q(D,54*scale) == (sign-1)*8*scale**2
        verified.add((scale, phase, sign))
    assert verified == set(product((1, 2, 5), (1, 1j, -1, -1j), (-1, 1)))
    # Same real velocity energy and ordered transfers; unequal viscous weights.
    records_by_radius = []
    for shell, expected_D in ((3, 1242), (5, 4182)):
        u = real_field({k: tuple((4 if magnitude(k) == shell else 1)*v for v in row)
                        for k, row in base.items()})
        flux, records = transfers(u)
        assert flux == -32 and dissipation(u) == expected_D
        assert sum(sum(abs(v)**2 for v in row) for row in u.values()) == 36
        records_by_radius.append(records)
    assert records_by_radius[0] == records_by_radius[1]
    print(f"NS8 PASS: full cubic shift coefficients, {len(verified)} signed triads, viscous thresholds.")


def check_dual(cost, edges, growth, budget, weights, loads):
    if len(weights) != len(cost) or len(edges) != len(loads) or len(edges) != len(growth):
        raise ValueError("Certificate requires one weight per mode and one load and growth per occurrence")
    if any(j < 0 or j >= len(cost) for edge in edges for j in edge):
        raise ValueError("Certificate references an unknown mode")
    assert all(0 <= x <= 1 for x in weights) and all(0 <= y <= g for y, g in zip(loads, growth))
    deficit = sum(g*max(0, 1-sum(weights[j] for j in e)) for e, g in zip(edges, growth))
    assert deficit <= budget
    paid = sum(c*x*x for c, x in zip(cost, weights))
    demand = [sum(e.count(j)*y for e, y in zip(edges, loads)) for j in range(len(cost))]
    norm = sum(Q(d*d, c) for d, c in zip(demand, cost))
    lower = max(0, sum(loads)-budget)**2/norm if norm else 0
    assert paid == lower
    return paid


def check_covers():
    # The preceding growing triad, conjugates and permutations grouped.
    cost = [54, 128, 250]
    scale = Q(3, 4)/sum(Q(1, c) for c in cost)
    assert check_dual(cost, [(0, 1, 2)], [8], 2, [scale/c for c in cost], [8]) == scale*Q(3, 4)
    # Two growing occurrences share one mode. Omitting the cross term would
    # claim 4/6 as a lower bound despite a feasible cost of 1/2.
    paid = check_dual([1]*5, [(0, 1, 2), (0, 3, 4)], [1, 1], 0,
                      [Q(1, 2)] + [Q(1, 4)]*4, [1, 1])
    assert paid == Q(1, 2) < Q(4, 6)
    assert check_dual([1, 1], [(0, 0, 1)], [1], 0, [Q(2, 5), Q(1, 5)], [1]) == Q(1, 5)
    # An unused third mode can have zero weight; omitting that coordinate
    # must be rejected even though the numerical cost matches.
    witness = [Q(2, 5), Q(1, 5), 0]
    assert check_dual([1]*3, [(0, 0, 1)], [1], 0, witness, [1]) == Q(1, 5)
    try:
        check_dual([1]*3, [(0, 0, 1)], [1], 0, witness[:-1], [1])
    except ValueError as exc:
        assert "one weight per mode" in str(exc)
    else:
        raise AssertionError("Accepted a certificate with an omitted mode")
    assert check_dual([1]*3, [(0, 1, 2)], [1], 1, [0]*3, [0]) == 0
    return paid


def transfer_records(edges, demand, rates):
    if len(edges) != len(demand) or len(edges) != len(rates):
        raise ValueError("Every transfer occurrence requires a demand and a rate")
    return tuple(zip(edges, demand, rates))


def cut_remainder(edges, demand, rates, capacity):
    # Integrate the worst excess at each transfer rate. Distinct occurrences
    # may have the same three frequencies. Do not combine their rates.
    vertices = sorted({v for e in edges for v in e})
    records = transfer_records(edges, demand, rates)
    subsets = [{v for v, flag in zip(vertices, mask) if flag}
               for mask in product((0, 1), repeat=len(vertices))]
    previous = result = 0
    for price in sorted(set(rates)):
        loss = max(sum(d for e, d, w in records
                       if w >= price and set(e) <= U) - capacity*len(U) for U in subsets)
        result += (price-previous)*loss
        previous = price
    return result


def direct_remainder(edges, demand, rates, capacity):
    # Independent enumeration of each whole demand unit, including refusal.
    # The incidence network has integral flows for integral capacities.
    units = [(e, r) for e, d, r in transfer_records(edges, demand, rates) for _ in range(d)]
    def best(i, used):
        if i == len(units):
            return 0
        edge, rate = units[i]
        options = [rate+best(i+1, used)]
        for v in set(edge):
            if used.get(v, 0) < capacity:
                options.append(best(i+1, {**used, v: used.get(v, 0)+1}))
        return min(options)
    return best(0, {})


def check_record_cuts():
    base = {(3, 0, 0): (0, 1, 0), (0, 4, 0): (0, 0, 1), (3, 4, 0): (0, 0, -1j)}
    u = real_field(base)
    _, records = transfers(u)
    edges, demand, rates = [], [], []
    for edge, _, value in records:
        if value >= 0:
            continue
        # All nonzero mode vectors have unit norm and a single parity tag.
        assert all(dot(u[j], tuple(x.conjugate() for x in u[j])) == 1 for j in edge)
        i, j, _ = sorted(map(magnitude, edge))
        d = (2*value/(i*j))**2
        assert 0 < d <= 1
        edges.append(edge)
        demand.append(d)
        rates.append(-value/d)
    assert len(edges) == 4 and set(demand) == {Q(1, 9)} and set(rates) == {18}
    # Every participating vertex is incident twice. Removing one at a time
    # stalls at 1/9. Fractional assignments already pay all at 2/27.
    assert all(sum(j in e for e in edges)==2 for j in u)
    assert cut_remainder(edges,demand,rates,Q(1,100))-Q(432,108) == Q(73,25)
    budgets = {}
    for b, remaining in [(0,8), (Q(1,27),4), (Q(2,27),0), (Q(1,9),0)]:
        budgets[b] = cut_remainder(edges,demand,rates,b)
        assert budgets[b] == remaining
        Z = sum(magnitude(k)**2 for k in u)
        assert 4*(8-remaining)**2 <= 3*b*Z**2*len(u)
    # Actual unequal signed magnitudes matter even at fixed total demand.
    graph = [(0,1,2), (0,1,2), (0,3,4), (1,3,4)]
    ds = [2,2,1,1]
    comparisons = set()
    for prices in product((1,3),repeat=4):
        for cap in (0,1,2):
            assert cut_remainder(graph,ds,prices,cap) == direct_remainder(graph,ds,prices,cap)
            comparisons.add((prices, cap))
    assert cut_remainder(graph,ds,[3,3,1,1],1)==3
    assert cut_remainder(graph,ds,[1,1,3,3],1)==1
    for evaluate in (cut_remainder, direct_remainder):
        assert evaluate(graph, ds, [1,1,3,0], 0) == 7
        try:
            evaluate(graph, ds, [1,1,3], 0)
        except ValueError as exc:
            assert "requires a demand and a rate" in str(exc)
        else:
            raise AssertionError("Accepted a transfer with an omitted rate")
    return budgets, comparisons


def check_kernels_and_pairs():
    from flint import arb
    from math import factorial

    # Integrate the power series exactly to r=128. The next term bounds
    # the alternating remainder (ratio < 5*128^2/(960*961) thereafter).
    # Beyond 128 the nonnegative kernel is bounded by 16.
    radial_orders = set()
    for s, target in [(2, 4*arb(2).log()), (3, 2*arb.pi()/3)]:
        def term(k):
            return Q((-1)**k*(2*4**k-8)*128**(2*k-s), factorial(2*k)*(2*k-s))
        value = sum(term(k) for k in range(2,481))
        error = abs(term(481))
        tail = Q(16,s*128**s)
        lo, hi = value-error, value+error+tail
        assert arb(lo.numerator)/lo.denominator < target < arb(hi.numerator)/hi.denominator
        assert hi-lo < Q(1,1000)
        radial_orders.add(s)

    # A triangle gradient has zero sum. Subtract the mean of the directed
    # loads to compute the adjoint in the gradient norm.
    directed_costs = {}
    for direction, load, cost in [(1, 3, 6), (-1, 1, 2)]:
        gradient = (1, direction, -1-direction)
        force = (load, direction*load, 0)
        projected = tuple(x-Q(sum(force),3) for x in force)
        assert projected == gradient
        assert dot(gradient,gradient) == 4*load-dot(projected,projected) == cost
        assert sum(x*x*Q(2,3) for x in force) != dot(projected,projected)
        directed_costs[direction] = cost

    # Full rectangle in the two phases, sampled at h=(0,pi/8,pi/8).
    pi = arb.pi()
    error = (arb(1)/8).union(-arb(1)/8)
    def velocity(j):
        theta = error+j*pi/2
        return 2*theta.cos()+2*(pi+error+theta).sin()
    left, mid, right = map(velocity, (-1,0,1))
    a, b = right-mid, mid-left
    assert -a > arb(5)/2 and abs(b) < arb(3)/2 and abs(a-b) > 1
    assert -3*(right-left)/arb(2).sqrt() > 15/(2*arb(2).sqrt())
    nu = arb(1)/108
    r = arb(2).sqrt()*pi/8
    # K >= 64, so the extreme bounds below cover all larger K.
    assert nu/(256*arb(432).sqrt()) < r < (256*12*arb(12).sqrt()/(nu*432)).sqrt()
    assert nu*6/(4*arb(3).sqrt()) < 1
    c = 4*arb(2).log()/(3*pi)
    assert 4-10*c > 1
    assert 25/(1024*pi*pi) > arb(24)/10000
    assert radial_orders == {2, 3} and directed_costs == {1: 6, -1: 2}
    print("NS9 PASS: two radial enclosures, two directed dual costs, spatial phase box.")


def check_histories():
    # At time zero pair the velocity with its length-five modes in H^1.
    # This tests the differentiated adjoint identity alone, without
    # assuming that this test minimizes a later record's gradient cost.
    u = real_field({(3,0,0): (0,1,0), (0,4,0): (0,0,1), (3,4,0): (0,0,-1j)})
    production = stress = 0
    for p,q in product(u, repeat=2):
        k = tuple(-x-y for x,y in zip(p,q))
        if k in u and magnitude(k) == 5:
            production -= 25j*dot(u[p],q)*dot(u[q],u[k])
            stress += 25j*dot(u[p],k)*dot(u[q],u[k])
    assert production == stress == 200
    for nu in (Q(1,108), Q(1,54), Q(2,3)):
        viscous = -2*nu*5**4
        test_rate = 2*nu*5**4
        assert int(production.real)+viscous+test_rate == stress
        assert int(production.real)+viscous-test_rate != stress

    # Unit mass blocks. The within-block term is a full product of two
    # time intervals, not the diagonal of a continuous time measure.
    tests = [tuple(int(i <= j <= i+1) for j in range(8)) for i in range(5)]
    tests.extend([(0,)*6+(1,3), (0,)*6+(1,-3)])
    u = (Q(1,4),)*6 + (Q(1,2),0)
    assert all(dot(f,u) == Q(1,2) for f in tests)
    def pair(A, B):
        return sum(dot(tests[i],tests[j]) for i in A for j in B)
    all_rows = set(range(len(tests)))
    remaining = {}
    for signed in (False,True):
        S, layers = all_rows.copy(), []
        while S:
            def degree(i):
                return sum(x if signed else max(0,x)
                           for x in (dot(tests[i],tests[j]) for j in S))
            if S == all_rows:
                assert degree(5) == degree(6) == (2 if signed else 10)
                assert not {i for i in S if degree(i)>12}
                # Using absolute overlaps gives 18 here and retains both.
                assert sum(abs(dot(tests[5],f)) for f in tests) == 18
            R = {i for i in S if degree(i)>3}
            if R == S:
                break
            A = S-R
            layers.append(A)
            assert pair(S,S)-pair(R,R) == 2*pair(A,S)-pair(A,A) <= 6*len(A)
            S = R
        assert layers == [({0,4,5,6} if signed else {0,4}), {1,3}, {2}]
        assert S == (set() if signed else {5,6})
        removed = all_rows-S
        assert len(removed)**2 <= 4*dot(u,u)*pair(removed,removed)
        assert pair(all_rows,all_rows) <= 6*len(removed)+pair(S,S)
        remaining[signed] = S
    assert remaining == {False: {5, 6}, True: set()}
    print("NS10 PASS: projected stress sign, heat cancellation, three removal rounds under both rules.")


def check_whole():
    # Exact angular identity before discarding the sign or either slot.
    vec = list(product(range(-2, 3), repeat=2))
    count = 0
    for a, b in product(vec, repeat=2):
        d = tuple(x-y for x, y in zip(a, b))
        v = tuple(x+y for x, y in zip(a, b))
        A, B = dot(a, a), dot(b, b)
        D = dot(d, d)
        total = 9*(A*A+B*B)-14*A*B-4*dot(a, b)**2
        assert total == D*dot(v, v)+8*dot(d, v)**2
        if D:
            image = tuple(D*x+2*dot(d, v)*y for x, y in zip(v, d))
            assert dot(image, image) == D*total
            assert all(x*x <= 9*D*(A*A+B*B) for x in image)
            if A == B:
                assert total <= 2*(A*A+B*B)
            count += 1
    assert count == len(vec)*(len(vec)-1)
    # Same three-mode velocity as the phase-box test, at its centre:
    # a=-4 and b=0 in the third coordinate, n_3=1/sqrt(2).
    a, b = 2*(-1)-2, 2-2
    W_squared = Q(9*(a+b)**2, 2)
    assert (a-b)**2*W_squared == Q(9*(a**4+b**4), 2)
    # For the same first increment, choosing b orthogonal with the
    # same length lowers the angular ceiling from nine to two.
    assert 9*(16**2+16**2)-14*16**2 == 2*(16**2+16**2)

    # A shared finite field. The loads for the two slots, then all
    # observations, are added in the dual before taking the norm.
    u = (Q(1,2), Q(-5,2), Q(3,2), Q(1,2))
    def costs(cells):
        g = [Q(0)]*len(u)
        X = Q(0)
        separate = Q(0)
        for weight, left, right in cells:
            for row in (left, right):
                value = dot(row, u)
                X += weight*value**4
                load = [weight*value**3*r for r in row]
                separate += dot(load, load)
                g = [v+w for v, w in zip(g, load)]
        assert dot(g, u) == X
        if not X:
            return X, X, separate
        q = [X*v/dot(g, g) for v in g]
        power = sum(w*(dot(a, q)**4+dot(b, q)**4) for w, a, b in cells)
        assert dot(g, q) == X and power >= X
        assert dot(u, q) == dot(q, q) == X**2/dot(g, g)
        diff = [v-w for v, w in zip(u, q)]
        assert dot(u, u) == dot(q, q)+dot(diff, diff)
        return X, dot(q, q), separate

    assert costs([]) == (0, 0, 0)
    # Identical observed slot values but different shared incidence.
    a, b, c = (1,-1,0,0), (0,1,-1,0), (-1,0,1,0)
    z = (-1,0,0,1)
    assert dot(z, u) == 0
    cases = [(1,a,b), (Q(3,2),c,a), (2,b,c)]
    X, cost, split = costs(cases)
    assert split*cost != X**2
    changed = [(1, tuple(r+s for r,s in zip(a,z)), b)]+cases[1:]
    X2, cost2, _ = costs(changed)
    assert X == X2 == 974 and cost < cost2 and costs(changed)[2] == split
    assert costs(list(reversed(cases))) == (X, cost, split)
    print(f"NS11 PASS: {count} ordered angular cases, same quartic {X}, costs {cost} and {cost2}.")


def check_shears():
    # A wave of squared amplitude b at frequency j contributes j*b/2 to A.
    orders = set()
    for n in range(1, 17):
        for h in (Q(-3, 2), Q(0), Q(5, 3)):
            m = n+1
            b = 2*abs(h)/m
            assert h + (-1 if h > 0 else 1)*m*b/2 == 0
            assert b/2 == abs(h)/m and m > n
            assert (m**3*b)*(b/2)**2 == 2*abs(h)**3
        # Equal radii allow equality only if all occupied modes agree in sign.
        for r,s in product((n,n+1), repeat=2):
            for sign in (-1,1):
                energy = Q(3,2)
                dissipation = r**3 + 2*s**3
                helicity = Q(r+2*sign*s,2)
                gap = dissipation*energy**2 - 2*abs(helicity)**3
                assert gap >= 0 and (gap==0) == (r==s and sign==1)
        J = range(1, n+2)
        c = {j: Q(1, prod(j*j-i*i for i in J if i != j)) for j in J}
        b = {j: 2*abs(c[j])/j for j in J}
        moments = [sum((1 if c[j] > 0 else -1)*b[j]*j**(2*r+1)/2 for j in J)
                   for r in range(n+1)]
        assert moments == [0]*n+[1]
        # Invert the full prefix on different signed weights, including zeros.
        data = {j:Q((-1)**j*(j%3), j+1) for j in J}
        readings = [sum(data[j]*j**(2*r) for j in J) for r in range(n+1)]
        for j in J:
            poly = [c[j]]
            for i in J:
                if i != j:
                    poly = [x-i*i*y for x,y in zip([0]+poly,poly+[0])]
            assert dot(poly, readings) == data[j]
        orders.add(n)
    # Initial H=0 yet its derivative equals -6 nu.
    assert (2*1-1*2)/2 == 0 and 2**3-2*1**3 == 6
    return orders


if __name__ == "__main__":
    centers = check_parity()
    shared_cost = check_covers()
    orders = check_shears()
    budgets, comparisons = check_record_cuts()
    assert set(centers) == set(product(range(4), repeat=2))
    assert shared_cost == Q(1, 2) and orders == set(range(1, 17))
    assert budgets == {0: 8, Q(1, 27): 4, Q(2, 27): 0, Q(1, 9): 0}
    assert comparisons == set(product(product((1, 3), repeat=4), range(3)))
    print(f"NS7 PASS: {len(centers)} centers, shared-mode cost {shared_cost}, "
          f"{len(orders)} shear orders, {len(budgets)} triad budgets, {len(comparisons)} cut comparisons.")
    check_increments()
    check_kernels_and_pairs()
    check_histories()
    check_whole()
