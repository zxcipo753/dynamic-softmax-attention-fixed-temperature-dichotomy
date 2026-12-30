#!/usr/bin/env python3
"""Finite arithmetic and combinatorial checks for the paper. Python 3.8+."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import isqrt
from random import Random

if not __debug__:
    raise SystemExit("Run with assertions enabled.")


def curve(x):
    return ((4 - x*x) / (4 + x*x))**2


def rates():
    lo, hi = F(701728, 10**6), F(701729, 10**6)
    deriv = lambda x: 16 - 32*x*x - x**4
    assert deriv(lo) > 0 > deriv(hi)
    assert F(42778, 10**5) < lo*curve(hi) < hi*curve(lo) < F(428, 1000)
    assert curve(F(1, 2)) == F(225, 289)
    for C in (F(3, 2), F(2), F(7), F(32)):
        t = curve(1/C)
        assert 1-t == C**-2/(1+1/(4*C*C))**2
        for i in range(101):
            g = F(i, 100)
            assert min(1, C*g)*curve(g) <= t
    for s, h in product([F(i, 25) for i in range(-25, 26)], repeat=2):
        g = h-s
        if 0 <= g <= F(3, 2):
            assert (1-s*s)*(1-h*h) <= (1-g*g/4)**2
            assert ((1-s*s)*(1-h*h) == (1-g*g/4)**2) == (h == -s)

    # Endpoint classes beyond the score grids, including caps below one.
    assert 2*curve(F(3, 2)) == F(98, 625) < curve(F(1))
    for i in range(97):
        C = F(i, 32)
        assert min(1, 2*C)*curve(F(3, 2)) <= min(1, C)*curve(F(1))
        cap = min(1, C)*F(9, 25)
        if C*C >= 3:
            assert cap <= 1-1/(C*C)
        else:
            assert 27*cap*cap <= 4*C*C
        for mesh in (1, 3, 7, 16):
            j = max(1, -(-i*mesh//32))
            high = F(j, mesh)
            assert 0 <= high-C <= F(1, mesh)
            for g in [F(0), F(1, 3), F(7, 10), F(1), F(3, 2)]:
                inc = min(1, high*g)-min(1, C*g)
                assert 0 <= inc <= F(3, 2*mesh)


def sign_radical(a, b, c):
    """True iff a+b sqrt(c) >= 0."""
    if b >= 0:
        return a >= 0 or a*a <= b*b*c
    return a >= 0 and a*a >= b*b*c


def lifted_ge(a, b, c, e, d):
    """Compare a+b sqrt(c) with e sqrt(d), without floating point."""
    pos = sign_radical(a, b, c)
    if pos != (e >= 0):
        return pos
    t = a*a+b*b*c-e*e*d
    return sign_radical(t, 2*a*b, c) if pos else sign_radical(-t, -2*a*b, c)


def projection_floor(direction, x, key):
    d = len(x)
    a = sum(g*y for g, y in zip(direction, x))
    b = direction[d + int(key)]
    c = d - sum(y*y for y in x)
    assert c >= 0
    lo, hi = -1-sum(map(abs, direction)), 1+sum(map(abs, direction))
    while hi-lo > 1:
        j = (lo+hi)//2
        if lifted_ge(a, b, c, j, d):
            lo = j
        else:
            hi = j
    return lo


def band_tuples(blocks, target, width):
    """Suffix sums and a search with no infeasible subtrees."""
    remain = [{0}]
    for block in reversed(blocks):
        remain.append({x+y for x in block for y in remain[-1]})

    def visit(path, val):
        i = len(path)
        if i == len(blocks):
            yield path
            return
        for j, x in enumerate(blocks[i]):
            if any(abs(val+x+z-target) <= width for z in remain[len(blocks)-i-1]):
                yield from visit(path+(j,), val+x)
    return list(visit((), 0))


def filters():
    for a, b, c, e, d in product(range(-3, 4), range(-3, 4), range(4),
                                   range(-4, 5), range(1, 5)):
        assert lifted_ge(a, b, c*c, e, d*d) == (a+b*c >= e*d)
    # Exact nonsquare boundary comparisons using sqrt(2).
    assert lifted_ge(0, -2, 2, -1, 8)
    assert not lifted_ge(-1, -2, 2, -1, 8)
    assert lifted_ge(1, 1, 2, 1, 5)
    assert not lifted_ge(1, 1, 2, 1, 6)
    rng = Random(8173)
    dirs = list(product((-1, 1), repeat=6))
    keys = list(product((-1, 1), repeat=4))
    witnessed, missed = 0, 0
    for _ in range(24):
        gs = [rng.sample(dirs, 4) for _ in range(3)]
        x = rng.choice(keys)
        q = [[projection_floor(g, x, False) for g in block] for block in gs]
        for h in (F(-1), F(-1, 2), F(0), F(1, 2), F(1)):
            got = band_tuples(q, 3*h, 1)
            oracle = [p for p in product(range(4), repeat=3)
                      if abs(sum(q[i][p[i]] for i in range(3))-3*h) <= 1]
            assert got == oracle
        for k in keys:
            p = [next((j for j, g in enumerate(block)
                       if projection_floor(g, k, True) == 1), None) for block in gs]
            # Here the norm lift vanishes, so dot/2 is already integral.
            assert p == [next((j for j, g in enumerate(block)
                               if sum(a*b for a, b in zip(k, g)) == 2), None) for block in gs]
            if None in p:
                missed += 1
            else:
                witnessed += 1
    assert witnessed and missed
    for v in (0, 1):
        x = (0, 0)
        g = (0, 0, -2, 3)
        assert projection_floor(g, x, v) == (-2, 3)[v]
    print("Score bands, integer projection tests and exponents passed.")


def slabs_and_budgets():
    # A small rational grid, independent of the asymptotic parameter choice.
    # The lift vanishes. Each sign sum is divided by two before projection.
    dirs = list(product((-2, 0, 2), repeat=4))
    z, u = (1, 1, -1, 1), (1, -1, -1, 1)
    for b in (2, 3, 5):
        for g in dirs:
            v = tuple(F(b*j, 2) for j in g) + (0, 0)
            for x, key in ((u, False), (z, True)):
                q = projection_floor(v, x, key)
                assert q == b*sum(i*j for i, j in zip(g, x))//4
                for t in (1, 2, 3, 5):
                    assert (q == t) == (4*t <= b*sum(
                        i*j for i, j in zip(g, x)) < 4*(t+1))
    # Exact tilt in direction (4,-3) perpendicular to (3,4). Use a
    # rational base so both the likelihood ratio and its product law
    # can be checked without evaluating an exponential.
    signs = list(product((-1, 1), repeat=6))
    keys = lambda a: 3*sum(a[:3])+4*sum(a[3:])
    orth = lambda a: 4*sum(a[:3])-3*sum(a[3:])
    hit = [a for a in signs if 2 <= keys(a) < 6]
    assert 0 < len(hit) < len(signs)
    for t in (F(2, 3), F(1), F(5, 4)):
        moment = sum(t**orth(a) for a in signs)/len(signs)
        tilted = sum(t**orth(a) for a in hit)/(len(signs)*moment)
        den = (t**4+t**-4)**3*(t**3+t**-3)**3
        assert moment == den/len(signs)
        assert sum(t**orth(a) for a in hit)/len(hit) == (
            moment*tilted*len(signs)/len(hit))
    # Conditional first-hit probabilities by enumerating a small alphabet.
    alphabet = hit[:3]+[a for a in signs if a not in hit][:3]
    first = Counter(next((a for a in block if a in hit), None)
                    for block in product(alphabet, repeat=4))
    assert first[None] == 3**4 and len({first[a] for a in hit[:3]}) == 1
    for den in (128, 1024, 8192):
        theta, zeta = F(1, den), F(8, den)
        for i in range(97):
            g = F(i, 64)
            num = (1-theta)*max(0, g-4*theta)**2
            assert 0 <= g*g-num <= 2*zeta
            W = (1-g*g/4)**2
            assert F(1, 8) <= W <= (1-g*g/4+zeta/2)**2 <= W+7*zeta
            if 0 < g < 1 and g > 3*zeta:
                assert 1-(g-3*zeta)**2+zeta <= 1-g*g+7*zeta
    print("Narrow slabs, tilt identities, first hits and exponent slack passed.")


def signed_lists():
    # The algorithm may choose any nonempty proper set. Isolated high and
    # low scores force opposite decisions even after half-prefix padding.
    for n in range(2, 9):
        for j, sign in product(range(n), (-1, 1)):
            base = [F((i % 3)-1, 16) for i in range(n)]
            base[j] = F(3*sign, 4)
            for scores in (base, [(s+1)/2 for s in base]):
                for mask in range(1, (1 << n)-1):
                    outside = max(s for i, s in enumerate(scores) if not mask >> i & 1)
                    inside = min(s for i, s in enumerate(scores) if mask >> i & 1)
                    if outside-inside <= F(1, 4):
                        assert bool(mask >> j & 1) == (sign == 1)
    print("Membership for isolated maxima and minima passed.")


def layout(ids, tags, L, H):
    """Return the explicit padded layout, or None for a failed tag event."""
    for ell in range(L+1):
        cells = [[] for _ in range(1 << ell)]
        for i in sorted(ids, key=lambda i: (tags[i], i)):
            cells[tags[i] >> (L-ell)].append(i)
        if len(cells[0]) <= H:
            if max(map(len, cells)) > 4*H:
                return None
            slots = [i for cell in cells for i in cell+[None]*(4*H-len(cell))]
            assert sorted(i for i in slots if i is not None) == sorted(ids)
            if len(slots) > 16*H*len(ids):
                return None
            return slots
    return None


def clipped():
    # Enumerate tied tags, empty prefixes, and invalid layouts on toy scales.
    bad = good = 0
    for tags in product(range(4), repeat=5):
        slots = layout(list(range(5)), tags, 2, 1)
        if slots is None:
            bad += 1
        else:
            good += 1
    assert bad and good
    # Scores use half units. n=16 makes the weights exact for C'=1.
    # Many overlapping visits, multiple buckets per level and partly read buckets.
    rng = Random(651)
    n, L, H = 16, 4, 2
    cuts = cold = 0
    for turn in range(60):
        level = [rng.randrange(-2, 3) for _ in range(n)]
        if turn == 0:
            level = [-2]*n
        w = [4**(a+2) for a in level]
        total = sum(w)
        buckets = []
        designated = {}
        for h, j in product(range(2, -3, -1), range(3)):
            tags = [rng.randrange(n) for _ in range(n)]
            cells = [[], [], []]
            for i in range(n):
                if (h == level[i] and j == 2) or rng.randrange(6) == 0:
                    cells[rng.randrange(3)].append(i)
                    if h == level[i]:
                        designated.setdefault(i, j)
            for ids in cells:
                if ids:
                    slots = layout(ids, tags, L, H)
                    assert slots is not None and len(slots) <= 16*H*len(ids)
                    order = [x for x in slots if x is not None]
                    buckets.append((2*4**(h+2), h, j, order, slots))
        charge = sum(len(ids)*min(F(1), F(u, total)) for u, _, _, ids, _ in buckets)
        for M in (0, 1, 4, 17, int(charge)+1, 10000):
            left, hot, remain = M, set(), []
            for u, h, j, ids, slots in buckets:
                hot.update(ids[:left])
                if len(ids) > left:
                    cuts += left > 0
                    remain.append((u, h, j, slots))
                left = max(0, left-len(ids))
            labels = Counter({i: w[i] for i in hot})
            length = sum(labels.values())
            for u, h, j, slots in remain:
                length += u*len(slots)
                if charge <= M:
                    assert u < total
                for i in slots:
                    if i is not None and i not in hot and level[i] == h and designated[i] == j:
                        assert w[i] <= u
                        labels[i] += sum(z < w[i] for z in range(u))
                        cold += 1
            assert [labels[i] for i in range(n)] == w
            if charge <= M:
                assert length <= (1+16*H*M)*total
            # Two independent attempts and conditioning on either succeeding.
            fail = length-total
            assert all(F(labels[i]*(length+fail), length*length-fail*fail) == F(w[i], total)
                       for i in range(n))
    assert cold and cuts
    print("Tagged buckets, partial scans and clipped proposal laws passed.")


def selection():
    # Only designated visits must survive. Insert arbitrary earlier qualifying
    # visits as well. Enumerate all deletions and all output lengths.
    rng = Random(63373)
    for scores in combinations_with_replacement(range(-3, 4), 4):
        levels = [2*((x+1)//2) for x in scores]
        hits = [(h, i) for i, h in enumerate(levels)]
        hits += [(rng.randrange(-2, 3)*2, rng.randrange(4)) for _ in range(13)]
        rng.shuffle(hits)
        hits.sort(key=lambda p: -p[0])
        for active in product([False, True], repeat=4):
            order = []
            for h, i in hits:
                if active[i] and scores[i] >= h-2 and i not in order:
                    order.append(i)
            assert len(order) == sum(active)
            for k in range(1, len(order)):
                assert max(scores[i] for i in order[k:]) <= min(scores[i] for i in order[:k])+2
    # All replacement sequences on four rows crossing one epoch boundary.
    n = 4
    for seq in product(range(n), repeat=n+1):
        table = {i: (i, 0) for i in range(n)}
        start, build, blocks = set(table.values()), {}, {}
        for time, i in enumerate(seq, 1):
            t = (time-1) % n + 1
            old = table[i]
            table[i] = (i, time)
            start.discard(old)
            for block in blocks.values():
                block.discard(old)
            for size in (1, 2, 4):
                end = (t-1)//size*size + size
                blocks.setdefault((end-size, end), set()).add(table[i])
            if i in build:
                build[i] = table[i]
            build[t-1] = table[t-1]
            rows, right = list(start), t
            while right:
                left = right-(right & -right)
                rows += list(blocks[left, right])
                right = left
            assert sorted(rows) == sorted(table.values())
            if t == n:
                assert build == table
                start, build, blocks = set(build.values()), {}, {}
    print("Descending lists, arbitrary deletions and epoch transitions passed.")


def score(x, key):
    return F(sum(a * b for a, b in zip(x, key)), len(x))


def weight(n, C, s, m):
    """Compute the integer weight a(s) by nested square roots."""
    P = 2*m
    scale = 1 << P
    e = C*(1+s)
    b, digits = divmod(int(e*scale), scale)
    y = scale
    for j in range(P):
        y = isqrt(scale * (n if (digits >> j) & 1 else 1) * y)
    return pow(n, b) * y


def arithmetic():
    cases = 0
    for n, C, den, m in product((3, 17, 128, 257), (1, 3, 7), (3, 5, 8, 12), (8, 16)):
        scale = 1 << (2*m)
        prev = 0
        for j in range(-den, den+1):
            s = F(j, den)
            a = weight(n, C, s, m)
            target = pow(n, C*(den+j))
            # Raise the relative error bounds to the denominator of s.
            assert pow(scale - (1 << m), den) * target <= pow(a, den) <= pow(scale, den) * target
            assert a >= prev > -1
            prev = a
            cases += 1
    # Rational caps and a zero coefficient, using exact powers to cancel roots.
    for C in (F(0), F(1, 64), F(3, 5), F(7, 4)):
        for j in range(-9, 10):
            s = F(j, 9)
            e = C*(1+s)
            a = weight(29, C, s, 12)
            t = 29**e.numerator
            r = e.denominator
            assert (2**24-2**12)**r*t <= a**r <= (2**24)**r*t
    # Uniform rejection from exactly 3 attempts, conditioned on success.
    for b in range(1, 18):
        base = 1 << (b-1).bit_length()
        hits = Counter(next((x for x in seq if x < b), -1)
                       for seq in product(range(base), repeat=3))
        assert hits[-1] == pow(base-b, 3) and hits[-1]*8 <= pow(base, 3)
        assert len({hits[j] for j in range(b)}) == 1
    print("integer weights", cases, "| capped uniform ranges 1..17")


def lower_gap():
    # Four arbitrary tests, repeated twice. The dummy uses seven of eight
    # final coordinates. Independently test every eight-bit acceptance mask.
    count = 0
    for q in (1, 2, 4):
        C, n, R = 16*(q+1), 128, 8
        dummy = tuple(z for t in range(R) for z in (0,)*q+(int(t < 7),))
        for msgs in product(range(q), repeat=4):
            for mask in product((0, 1), repeat=4):
                x, key = [], []
                for j, (msg, ok) in enumerate(zip(msgs*2, mask*2)):
                    x.extend([ok if z == msg else (z+j) % 2 for z in range(q)] + [1])
                    key.extend([int(z == msg) for z in range(q)] + [0])
                assert set(x+key+list(dummy)) <= {0, 1}
                assert len(x) == len(key) == len(dummy) <= (n-1).bit_length()**2
                e, ed = C*score(x, key), C*score(x, dummy)
                assert e == 16*F(sum(mask), 4) and ed == 14
                count += 1
        for mask in product((0, 1), repeat=8):
            f = F(sum(mask), 8)
            for scale in (C, C+1, 2*C, F(31*C, 4), n*n*C):
                gap = F(scale, q+1)*(f-F(7, 8))
                if f == 1:
                    assert gap >= 2
                    assert F(2*n, 2*n+1)-F(1, 10) > F(1, 2)
                elif f <= F(3, 4):
                    assert gap <= -2
                    assert F(1, 1+n*n)+F(1, 10) < F(1, 2)
                else:
                    assert gap == 0
    for k, delta in product(range(1, 21), (F(1, 2), F(1, 20), F(1, 1000))):
        lam = F(1, 2*k)
        eta = lam*delta
        assert eta <= F(1, 4)
        assert eta/4 + max(1+lam*(k-1), 2-eta) == 2-3*eta/4 < 2-eta/2
    print("MA block gadgets", count, "| preprocessing tradeoffs", 60)


def median_gap():
    """Check an ambiguous proof as well as the two separated cases."""
    q, n, tests = 2, 64, 8
    C = 16*(q+1)
    key = (1, 0, 0)*tests
    dummy = (0, 0, 1)*7+(0, 0, 0)
    half, tol = F(1, 2), F(1, 10)
    checked = 0
    for accepted in (6, 7, 8):
        x = tuple(a for j in range(tests) for a in (int(j < accepted), 0, 1))
        assert len(x) == len(key) == len(dummy) <= pow((n-1).bit_length(), 2)
        e, ed = C*score(x, key), C*score(x, dummy)
        assert e == 2*accepted and ed == 14
        # Equal numbers of identical real and dummy keys.
        real = pow(F(n), int(e))
        answer = real/(real + pow(F(n), int(ed)))
        assert (answer == half) == (accepted == 7)
        extremes = (answer-tol, answer+tol)
        # With three accurate copies out of five, only the median's
        # accuracy is guaranteed. Either decision is possible at a tie.
        decisions = set()
        for samples in product(extremes + (F(-1), F(2)), repeat=5):
            if sum(abs(z-answer) <= tol for z in samples) < 3:
                continue
            median = sorted(samples)[2]
            assert abs(median-answer) <= tol
            decisions.add(median > half)
            checked += 1
        assert decisions == {6: {False}, 7: {False, True}, 8: {True}}[accepted]
    print("median estimates", checked, "| ambiguous acceptance fraction 7/8 included")


def dyadic(lo, hi):
    """Maximal aligned intervals covering the integer segment [lo,hi]."""
    while lo <= hi:
        size = 1
        while not lo % (2*size) and lo+2*size-1 <= hi:
            size *= 2
        yield lo, lo+size-1
        lo += size


def postings(i, state):
    # Three IDs. Two records per ID, positions depend on its key and label.
    return (4*state+i, 16+4*((state+i) % 4)+i)


def trace(db, query):
    order = sorted((p, i) for i, state in enumerate(db) for p in postings(i, state))
    replies, touched, intervals = [], set(), set()
    h = query
    for j in range(5):
        if j == 2:
            i = h % 3
            replies.append((i, db[i]))
            touched.add(i)
            h = (h+13*db[i]+1) % 32
            continue
        lo, hi = sorted((h, (7*h+3*j+5) % 32))
        acceptable = [(p, i) for p, i in order if lo <= p <= hi]
        if acceptable:
            p, i = acceptable[-1 if h % 2 else 0]
            replies.append((p, i, db[i]))
            touched.add(i)
            if h % 2:
                lo = p
            else:
                hi = p
            h = (h+p+5*i+4*j) % 32
        else:
            replies.append(None)
            h = (11*h+7) % 32
        for a, b in dyadic(lo, hi):
            assert sum(a <= p <= b for p, _ in order) <= 1
            intervals.add((a, b))
    return replies, touched, intervals


def adaptive_obstruction():
    interval_count = 0
    for lo in range(64):
        for hi in range(lo, 64):
            nodes = list(dyadic(lo, hi))
            assert len(nodes) <= 2*6+2
            assert [p for a, b in nodes for p in range(a, b+1)] == list(range(lo, hi+1))
            for a, b in nodes:
                size = b+1-a
                assert not (size & (size-1)) and a % size == 0
            interval_count += 1
    changes = insert_only = trials = 0
    for db in product(range(4), repeat=3):
        for x in range(32):
            old, seen, nodes = trace(db, x)
            assert len(nodes) <= 5*(2*5+2)
            for j, new in product(range(3), range(4)):
                rep, _, _ = trace(db[:j]+(new,)+db[j+1:], x)
                trials += 1
                if rep != old:
                    changes += 1
                    if j not in seen:
                        insert_only += 1
                        assert any(a <= p <= b for p in postings(j, new) for a, b in nodes)
    assert 0 < insert_only < changes < trials
    # Bonami-Beckner for all indicator functions of three bits, rho=1/2,
    # q=2, p=5/4. Each noise matrix row has denominator 64.
    kernel = [[pow(3, 3-bin(x ^ y).count("1")) for y in range(8)] for x in range(8)]
    assert all(sum(row) == 64 for row in kernel)
    for bits in product((0, 1), repeat=8):
        numerators = [sum(a*b for a, b in zip(row, bits)) for row in kernel]
        assert pow(F(sum(z*z for z in numerators), 8*pow(64, 2)), 5) <= pow(F(sum(bits), 8), 8)
    for h in (2, 4, 8, 16, 32):
        D = [[pow(-1, bin(i & j).count("1")) for j in range(h)] for i in range(h)]
        for i, j in product(range(h), repeat=2):
            assert sum(a*b for a, b in zip(D[i], D[j])) == h*(i == j)
    print("dyadic covers", interval_count, "| adaptive replacements", trials,
          "| changed", changes, "| changes without reading old ID", insert_only)
    print("cube noise indicators", 256, "| Hadamard orders 2..32 by doubling")


def field_checks():
    """Test the integer lifts in a quadratic field, with a nontrivial basis."""
    # F_5[t]/(t^2-3). Use the entire multiplicative group repeated to
    # length 32*l. This checks a witness, not the general existence argument.
    p, T, ell = 5, 2, 3
    m, H = 32*ell, 2*T*ell*(p-1)
    multipliers = list(range(1, p))*(m//(p-1))
    assert 3 not in {i*i % p for i in range(p)}
    for w in range(1, p):
        assert sum(4*min(a*w % p, -a*w % p) >= p for a in multipliers) >= m//4
    def mul(a, b):
        x, y = a
        u, v = b
        return (x*u+3*y*v) % p, (x*v+y*u) % p

    field = list(product(range(p), repeat=2))
    basis = [(2**b, 0) for b in range(ell)]+[(0, 2**b) for b in range(ell)]
    # Test each summand at bit level, then add all pairs of attainable lifts.
    for alpha, h in product(range(1, p), range(2)):
        lifts = set()
        for a, b in product(field, repeat=2):
            x = [(v >> bit) & 1 for v in a for bit in range(ell) for _ in range(p-1)]
            y = [int(j < alpha*mul(z, b)[h] % p) for z in basis for j in range(p-1)]
            value = sum(i*j for i, j in zip(x, y))
            target = alpha*mul(a, b)[h] % p
            assert len(x) == len(y) == H//T and value % p == target
            lifts.add((value, target))
        for (u, a), (v, b) in product(lifts, repeat=2):
            assert 0 <= u+v <= H and (u+v-a-b) % p == 0
            for claim in range(H+1):
                r = (a+b-claim) % p
                assert abs(u+v-claim) >= min(r, p-r)
    # For every nonzero field error, minimize each discrepancy over all
    # (even unbounded) congruent claims. Check the concatenated gap.
    for err in field[1:]:
        losses = [min(a*w % p, -a*w % p)**2 for a in multipliers for w in err]
        assert 64*sum(losses) >= m*p*p
    for p in (5, 7, 11, 17, 31, 67, 131, 257):
        ell = (p-1).bit_length()
        m = 32*ell
        H = 2*(p-1)*ell*(p-1)
        width, peak = 10*m*H*H, 4*m*H*H
        gap = m*p*p//1280
        scale = (4*width+gap-1)//gap
        assert 1 <= gap <= peak <= width
        assert F(scale*gap, 2*width) >= 2
        assert scale*(F(m*p*p, 640)-gap) >= 4*width
    print("Modular products, integer lifts and Boolean dummy gaps passed.")


def promised_rates():
    # Normalize the exponent comparison by 1/(1-v^2).
    for s, h in product([F(i, 20) for i in range(-20, 21)], repeat=2):
        v = max(0, h-max(s, 0))
        if v:
            assert (1-s*s)*(1-h*h) <= 1-v*v
            for C in (F(0), F(1, 32), F(3, 4), F(1), F(5, 4), F(7, 4), F(2), F(3)):
                charge = min(1, C*v)*(1-v*v)
                if C*C >= 3:
                    assert charge <= 1-1/(C*C)
                else:
                    assert 27*charge*charge <= 4*C*C
    # n=4 and C'=2 make quarter-grid scores give rational weights.
    n = 4
    for row in combinations_with_replacement(range(-4, 5), n):
        Z = sum(F(2)**s for s in row)
        if sum(row) >= 0:
            assert Z >= n
        if Z < n:
            continue
        for h in range(-4, 5):
            for g in range(5):
                ids = [s for s in row if max(0, h-max(s, 0)) == g]
                for part in ([s for s in ids if s < 0], [s for s in ids if s >= 0]):
                    assert len(part)*F(2)**h/Z <= 2**g
    # Exhaust all free sign pairs for small planted and background keys.
    d0, prefix = 5, 2
    signs = list(product((-1, 1), repeat=d0))
    for x, y in product(signs, repeat=2):
        before = score(x, y)
        after = score((1,)*prefix+x, (1,)*prefix+y)
        assert after == (prefix+d0*before)/(d0+prefix)
        assert 0 <= after-before <= F(2*prefix, d0+prefix)
    print("Mass bounds, nonnegative-score rates and prefix shifts passed.")


def binary_witnesses():
    # Expand a bounded integer identity into unary Boolean products.
    for p, q in product(product(range(3), repeat=2), repeat=2):
        x = [int(i < z) for z in p for i, j in product(range(2), repeat=2)]
        y = [int(j < z) for z in q for i, j in product(range(2), repeat=2)]
        m = sum(a*b for a, b in zip(p, q))
        B = len(x)
        assert m == sum(a*b for a, b in zip(x, y))
        for c in range(B+1):
            left, right = [], []
            for i, j in product(range(B), repeat=2):
                left.extend((1-x[i]*x[j], x[i]*x[j]))
                right.extend((1, 1-y[i]*y[j]))
            left += x*(2*c)+[1]*(B*B-c*c)
            right += y*(2*c)+[1]*(B*B-c*c)
            assert len(left) == len(right) <= 5*B*B
            assert sum(a*b for a, b in zip(left, right)) == 2*B*B-(m-c)**2
    for h in (4, 16, 64):
        D = [[(-1)**bin(i & j).count("1") for j in range(h)] for i in range(h)]
        V = [[(-1)**bin((i & (i >> 1)) & 0x55).count("1")*a for a in D[i]]
             for i in range(h)]
        DV = [[sum(a*b for a, b in zip(r, c)) for c in zip(*V)] for r in D]
        assert all(abs(a) == isqrt(h) for row in DV for a in row)
        for i, j in product(range(h), repeat=2):
            assert sum(a*b for a, b in zip(DV[i], V[j])) == h*D[i][j]
    print("Boolean squared-distance and signed Hadamard factors passed.")


def history_laws():
    # A persistent two-valued seed and a binary answer. The second query
    # uses the first answer. Enumerate kernels with a biased seed posterior.
    def prob(p, a):
        return p if a else 1-p

    def tv(p, q):
        return sum(abs(x-y) for x, y in zip(p, q))/2

    unit = [F(t, 4) for t in range(5)]
    for u, v, w, y in product(unit, repeat=4):
        first = [u, v]
        real = [[w, y], [1-w, 1-y]]
        ideal = [F(1, 3), F(2, 3)]
        start = [prob(first[s], a)/2 for s, a in product(range(2), repeat=2)]
        error = tv(start, [F(1, 4)]*4)
        pairs = list(product(range(2), repeat=3))
        actual = [prob(first[s], a)*prob(real[s][a], b)/2 for s, a, b in pairs]
        target = [prob(ideal[a], b)/4 for s, a, b in pairs]
        step = sum(abs(real[s][a]-ideal[a])/4 for s, a in product(range(2), repeat=2))
        assert tv(actual, target) <= error+step
    print("Persistent private seeds and adaptive two-query kernels passed.")


def dynamic_batches():
    """Check the delayed cover, including partially filled nonbinary epochs."""
    rng = Random(4315)
    for n in (5, 7, 8, 9, 16, 29):
        # t is the number of global replacements, E the epoch starting time.
        for trial in range(20):
            live = [(i, 0) for i in range(n)]
            bases = {0: set(live)}
            batches = {}
            for time in range(1, 4*n+1):
                E = (time-1)//n*n
                if time == E+1:
                    bases[E] = set()
                i = rng.randrange(n) if trial else 0
                old = live[i]
                live[i] = (i, time)
                for b in list(bases.values())+list(batches.values()):
                    b.discard(old)
                for j in range(4*(time-E-1), min(n, 4*(time-E))):
                    if live[j][1] <= E:
                        bases[E].add(live[j])
                for p in range(n.bit_length()):
                    size = 1 << p
                    start = E+(time-E-1)//size*size
                    if start+size <= E+n:
                        batches.setdefault((start, size), set()).add(live[i])
                # Check a ready base at each transition.
                if time == E+n:
                    assert bases[E] == {row for row in live if row[1] <= E}
                base = max(0, E-n)
                parts = [list(bases[base])] if E else [[r for r in live if r[1] == 0]]
                for E0 in range(base, E+1, n):
                    left = E0
                    while left < min(E0+n, time):
                        choices = [s for a, s in batches if a == left and
                                   (s == 1 or a+2*s <= time)]
                        length = max(choices)
                        parts.append(list(batches[left, length]))
                        left += length
                assert sorted(x for part in parts for x in part) == live
                assert len(parts) <= 1+8*n.bit_length()
    # A ready pool being deleted from stays valid throughout its rebuild.
    for den in (9, 16, 31, 64):
        e = F(1, den)
        for m in range(16*den+1, 32*den):
            cap = (m+32*den-1)//(32*den)
            assert e+F(2, m)+F(2*cap, m) < 2*e
    print("Delayed intervals, base snapshots and rebuilding deadlines passed.")


def centers():
    rng = Random(139)
    e = F(1, 10)
    step = 1 << 12
    assert F(1, step) <= e**2/32
    shifts = reached = 0
    for _ in range(18):
        keys = {i: (F(rng.choice([-4, -1, 2, 3, 4]), 4),
                    F(rng.choice([-1, 1, 3, 4]), 4)) for i in range(512)}
        todo = [(list(keys), (F(0), F(0)), 0)]
        seen = set()
        x = (F(3, 4), -1)
        while todo:
            ids, c, depth = todo.pop()
            if not ids:
                continue
            assert depth*e**2 <= 2
            y = {i: tuple(a-b for a, b in zip(keys[i], c)) for i in ids}
            mu = tuple(sum(v)/len(ids) for v in zip(*y.values()))
            assert all(score(z, z) <= 1 for z in y.values())
            assert all(score(x, c)+score(x, y[i]) == score(x, keys[i]) for i in ids)
            if len(ids) <= 16/e or score(mu, mu) <= e*e:
                assert not seen.intersection(ids)
                seen.update(ids)
                continue
            u = tuple(F(int(v*step), step) for v in mu)
            moved = [i for i in ids if 2*score(y[i], u)-score(u, u) >= e**2/2]
            assert len(moved) >= len(ids)*e**2/4
            # Test arbitrary interleaved deletions, with a frozen split vector.
            survive = set(ids)
            for j in rng.sample(ids, min(len(ids), 3)):
                survive.remove(j)
            assert len(survive.difference(moved)) <= len(ids)*(1-e**2/4)
            todo.append(([i for i in ids if i not in moved], c, depth))
            todo.append((moved, tuple(a+b for a, b in zip(c, u)), depth+1))
            shifts += 1
            reached = max(reached, depth+1)
        assert seen == set(keys)
    assert shifts and reached >= 2
    print("Dyadic translations, shrinkage and exact score recovery passed.")


def centered_lists():
    # Scalar residuals and actual shifts in units of 1/100. Synthesize complete
    # designated visits and arbitrary extra visits. Check all merged prefixes.
    rng = Random(49473)
    e, slack, mesh = 10, 60, 4
    h0 = slack-3*e
    for _ in range(40):
        seq, actual = [], {}
        for t in (-23, 8, 19):
            residual = [a for _ in range(104) for a in (rng.randint(0, 18),)]
            residual += [-a for a in residual]
            for _ in range(4):
                a = rng.randint(36, 72)
                residual.extend([a, -a])
            left = set(range(len(residual)))
            for i, a in enumerate(residual):
                actual[t, i] = a+t
            visits = [(-((-a)//mesh)*mesh, i) for i, a in enumerate(residual)]
            visits += [(mesh*rng.randrange(8, 21), rng.randrange(len(residual)))
                       for _ in range(35)]
            def select(i, h):
                assert residual[i] >= h-slack and max(residual[j] for j in left) <= h
                seq.append((t+h, (t, i)))
                left.remove(i)
            for h, i in sorted(visits, reverse=True):
                if h > h0 and i in left and residual[i] >= h-slack:
                    select(i, h)
            while 2*(len(residual)-len(left))*100 < e*len(residual):
                path = sorted(left)
                while len(path) > 1:
                    mid = len(path)//2
                    path = max((path[:mid], path[mid:]),
                               key=lambda js: F(sum(residual[j] for j in js), len(js)))
                select(path[0], h0)
            for i in sorted(left, key=residual.__getitem__, reverse=True):
                select(i, residual[i])
        order = [actual[k] for _, k in sorted(seq, key=lambda pair: -pair[0])]
        assert len(order) == len(actual)
        minimum = order[0]
        for z in order[1:]:
            assert z <= minimum+slack
            minimum = min(minimum, z)
    print("Merged priorities and low-score completion passed.")


def thin_background():
    u, v = F(3, 8), F(9, 64)
    beta = 1-u*(1+v)
    a2 = (1-u*u)*(1-v*v)
    assert beta+u*v == 1-u and 0 < beta*beta < a2
    assert beta*(1-beta*beta/a2) == F(617937, 1766600) > F(3497, 10000)
    u = F(187, 500)
    v = u*u
    beta = 1-u*(1+v)
    a2 = (1-u*u)*(1-v*v)
    assert 0 < beta*beta < a2 and beta*(1-beta*beta/a2) > F(34979, 100000)
    r = F(47, 72)
    assert r*(1-r*r)/(2-r) == F(139825, 502848) > F(278066, 10**6)
    assert (1-F(2, 3)**2)/2 == F(5, 18)
    r = F(13, 20)
    assert r*(1-r*r)/(2-r) == F(1001, 3600) > F(5, 18)
    for C in (F(51, 100), F(3, 4), F(1), F(4, 3), F(2), F(4)):
        for r in (F(j, 20) for j in range(1, 20)):
            if C*r >= 1:
                continue
            z = (1-C*r)/(C*(2-r))
            beta = 1-2*C*z
            assert 0 <= z < 1 and 0 < beta <= 1
            assert beta == (2*C-1)*r/(2-r) == C*r*(1-z)
            assert beta+C*z == 1-C*z
    assert F(1, 4)+F(3, 4)*F(2, 3) == 1-F(1, 4)
    # A single fixed subset is chosen by the average over all seeds.
    for cells in product(range(3), repeat=8):
        totals = [cells[j]+cells[j+4] for j in range(4)]
        active = sorted(range(4), key=totals.__getitem__)[:2]
        assert 2*sum(totals[j] for j in active) <= sum(totals)
    print("Active-index budgets and the coefficient-one lower bound passed.")


def repeated_keys():
    # All ways to pair two physical addresses into a source in a table of
    # three rows. Distinct indices keep their own encodings. Compare entire
    # adaptive traces, including insertion without returning an old copy.
    inserted = 0
    for one in range(3):
        pair = [i for i in range(3) if i != one]
        for a, b, q in product(range(4), range(4), range(32)):
            db = tuple(a if i == one else b for i in range(3))
            old, seen, nodes = trace(db, q)
            for group in ([one], pair):
                for new in range(4):
                    alt = tuple(new if i in group else db[i] for i in range(3))
                    changed = trace(alt, q)[0] != old
                    if changed and seen.isdisjoint(group):
                        assert any(lo <= p <= hi for lo, hi in nodes
                                   for i in group for p in postings(i, new))
                        inserted += len(group) > 1
    assert inserted > 0
    for n in range(2, 69):
        for N in range(1, n+1):
            assert F(n, n//N) <= 2*N
    for sigma in (F(0), F(1, 10), F(1), F(3), F(19)):
        for C in (F(i, 32) for i in range(1, 33)):
            beta = C*C/(4*(1+sigma))
            x = beta/(1+sigma)
            rho = beta/C
            first2 = beta*(1-rho*rho)
            second2 = rho*rho*(1+sigma-beta)
            assert 0 < beta < C and beta < 1 and beta*(1+sigma) < C*C
            assert first2 == beta*(1-x/4) and second2 == beta*(1-x)/4
            target = C*C/(16*(1+sigma))
            # Compare sqrt(first2) - sqrt(second2) with sqrt(target).
            diff = first2-second2-target
            assert diff >= 0 and diff**2 >= 4*second2*target
    assert F(1, 3)*(1-F(1, 9)) == 4*F(2, 27)
    assert F(1, 9)*F(2, 3) == F(2, 27)
    print("Repeated sources, retained intervals and small-coefficient bounds passed.")


def main():
    filters()
    slabs_and_budgets()
    signed_lists()
    rates()
    thin_background()
    repeated_keys()
    dynamic_batches()
    centers()
    centered_lists()
    promised_rates()
    binary_witnesses()
    history_laws()
    clipped()
    selection()
    arithmetic()
    lower_gap()
    median_gap()
    field_checks()
    adaptive_obstruction()
    print("PASS. Finite checks only. The asymptotic bounds are analytic.")


if __name__ == "__main__":
    main()
