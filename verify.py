#!/usr/bin/env python3
"""Exact finite tests for the accompanying proofs. Python 3.9+, standard library."""
from bisect import bisect_right
from collections import Counter
from fractions import Fraction as F
from itertools import accumulate, combinations_with_replacement, product
from math import comb, isqrt
from random import Random

if not __debug__:
    raise SystemExit("Run without -O to enable the assertions.")


def ceil_root(n, d):
    a, b = 0, 1 << ((n.bit_length() + d - 1) // d)
    while b - a > 1:
        z = (a + b) // 2
        if pow(z, d) >= n:
            b = z
        else:
            a = z
    assert pow(b - 1, d) < n <= pow(b, d)
    return b


def score(x, key):
    return F(sum(a * b for a, b in zip(x, key)), len(x))


def pilot_and_bits():
    # All tie patterns in sorted order. Counts include every ordered pilot.
    patterns = 0
    for n in range(2, 12):
        draws = ceil_root(n, 8)
        k = ceil_root(pow(n, 13), 16)
        u = ceil_root(pow(n, 15) + 1, 16) - 1
        for breaks in product((0, 1), repeat=n - 1):
            before = bad_lo = bad_hi = mass = 0
            for rank, last in enumerate(breaks + (1,), 1):
                if not last:
                    continue
                count = pow(n - before, draws) - pow(n - rank, draws)
                mass += count
                if rank < k:
                    bad_lo += count
                if before > u:
                    bad_hi += count
                before = rank
            assert mass == pow(n, draws)
            assert bad_lo <= pow(n, draws) - pow(n - k + 1, draws)
            assert bad_hi <= pow(n - u - 1, draws)
            patterns += 1
    # A rational threshold, including negative non-dyadics. The key sign
    # on the second branch is always +1. Enumerate actual rounding seeds.
    grid = [F(i, 2) for i in range(-2, 3)]
    law = {}
    for a, b in product(grid, repeat=2):
        law[a, b] = F(sum((i < 2*(1+a)) == (j < 2*(1+b))
                          for i, j in product(range(4), repeat=2)), 16)
    vectors = list(product(grid, repeat=2))
    cases = 0
    for x, key in product(vectors, repeat=2):
        s = score(x, key)
        for j in range(-3, 4):
            t = F(j, 3)
            p = sum(law[a, b] for a, b in zip(x, key))/4 + (1-t)/4
            assert p == F(1, 2) + (s-t)/4
            cases += 1
    for m in range(1, 12):
        assert sum(comb(2*m+1, j)*pow(7, 2*m+1-j)
                   for j in range(m+1, 2*m+2)) * pow(2, m) <= pow(8, 2*m+1)
    print("pilot tie patterns", patterns, "| bit identities", cases)


def radius(L, C):
    return (L * (16*C - 5)) // (32*C)


def masks(L, r, lo=0, mask=0):
    yield mask
    if r > 0:
        for j in range(lo, L):
            yield from masks(L, r-1, j+1, mask ^ (1 << j))


def binomial(L, cutoff, p):
    """Return (upper-tail integer numerator, common denominator)."""
    a, b = p.numerator, p.denominator - p.numerator
    w, total, upper = pow(b, L), 0, 0
    for j in range(L+1):
        total += w
        if j >= cutoff:
            upper += w
        if j != L:
            w, rem = divmod(w*(L-j)*a, (j+1)*b)
            assert rem == 0
    assert total == pow(a+b, L)
    return upper, total


def enumeration():
    # ln(2)<3/4 and exp(4)>16 by rational Taylor lower bounds.
    assert 1 + F(3, 4) + F(9, 32) > 2 and 32*F(3, 4) < 25
    assert 1 + 4 + 8 + F(64, 6) > 16
    checks = 0
    for L, C in product(range(1, 15), (1, 2, 3, 11)):
        r = radius(L, C)
        addr = list(masks(L, r))
        assert len(addr) == len(set(addr)) == sum(comb(L, j) for j in range(r+1))
        center = (pow(2, L)-1)//3
        expected = {z for z in range(pow(2, L))
                    if 32*C*(L-bin(z ^ center).count("1")) >= L*(16*C+5)}
        assert expected == {center ^ mask for mask in addr}
        checks += 1
    for C in (1, 2):
        L = 2048*C*C
        n = 1 << L
        M = 1 << (L - L//(16*C*C))
        cut = L - radius(L, C)
        far, den = binomial(L, cut, F(1, 2))
        near, denom = binomial(L, cut, F(1, 2)+F(3, 16*C))
        assert den == n and 0 < far <= M
        assert (denom - near)*16 < denom
        # All n identical rows: full cost is n with probability far / den.
        # Paying for empty addresses costs far, even on an entirely empty scan.
        assert 32*M < n and far*n <= den*M and far*16 <= den
        assert pow(M, 16) >= pow(n, 15) and pow(M, 16*C*C) == pow(n, 16*C*C-1)
        assert F(1, 16*C*C) > F(1, 65536*C*C)
        print("ball L", L, "| addresses < 2^%d" % far.bit_length(),
              "| cap 2^%d < n" % ((32*M).bit_length()-1),
              "| exact miss < 1/16")
    print("enumeration sets", checks)


class Table:
    """One mutable dense directory, independent key coins per bit, shared across IDs."""
    def __init__(self, rows, rng):
        self.L = L = (len(rows)-1).bit_length()
        d = len(rows[0][0])
        self.bits = [(rng.randrange(2), rng.randrange(d), rng.randrange(4)) for _ in range(L)]
        self.head = [-1]*(1 << L)
        self.prev = [-1]*len(rows)
        self.nxt = [-1]*len(rows)
        self.addr = [-1]*len(rows)
        for i, (key, _) in enumerate(rows):
            self.insert(i, key)

    def key_sig(self, key):
        return sum(1 << j for j, (coord, h, seed) in enumerate(self.bits)
                   if not coord or seed < 2*(1+key[h]))

    def query_sig(self, x, t, rng):
        z = 0
        for j, (coord, h, _) in enumerate(self.bits):
            p = (1+(x[h] if coord else -t))/2
            if rng.randrange(p.denominator) < p.numerator:
                z |= 1 << j
        return z

    def insert(self, i, key):
        a = self.key_sig(key)
        j = self.head[a]
        self.prev[i], self.nxt[i] = -1, j
        if j >= 0:
            self.prev[j] = i
        self.addr[i], self.head[a] = a, i

    def replace(self, i, key):
        a, p, j = self.addr[i], self.prev[i], self.nxt[i]
        if p < 0:
            self.head[a] = j
        else:
            self.nxt[p] = j
        if j >= 0:
            self.prev[j] = p
        self.insert(i, key)

    def scan(self, center, r, cap):
        out, lookups = [], 0
        for flip in masks(self.L, r):
            lookups += 1
            i = self.head[center ^ flip]
            while i != -1:
                out.append(i)
                if len(out) == cap:
                    return out, lookups
                i = self.nxt[i]
        return out, lookups

    def audit(self, rows):
        seen = set()
        for a, i in enumerate(self.head):
            p = -1
            while i != -1:
                assert i not in seen and self.prev[i] == p
                assert a == self.addr[i] == self.key_sig(rows[i][0])
                seen.add(i)
                p, i = i, self.nxt[i]
        assert seen == set(range(len(rows)))


def dynamic():
    rng = Random(123125)
    n, d = 47, 3
    unit = (F(1),)*d
    rows = [(unit, pow(-1, i)) for i in range(n)]
    a = Table(rows, rng)
    # Rig the center to produce a shared overflowing list, then one empty address.
    ids, count = a.scan(a.addr[0], 2, 5)
    assert len(ids) == 5 and count == 1
    assert a.scan(a.addr[0] ^ 1, 0, 5) == ([], 1)
    choices = list(product((F(-1), F(-1, 2), F(0), F(1, 2), F(1)), repeat=d))
    nchecks = 0
    for step in range(320):
        i = 0 if step % 3 == 0 else rng.randrange(n)
        key = rng.choice(choices) if step % 5 else unit
        rows[i] = key, rng.choice((-1, 0, 1))
        a.replace(i, key)
        a.audit(rows)
        x = rng.choice(choices)
        t = max(score(x, rows[rng.randrange(n)][0]) for _ in range(3))
        center = a.query_sig(x, t, rng)
        r = radius(a.L, step % 4 + 1)
        expected = {j for j, (k, _) in enumerate(rows)
                    if bin(a.key_sig(k) ^ center).count("1") <= r}
        ids, lookups = a.scan(center, r, n+1)
        assert len(ids) == len(set(ids)) and set(ids) == expected
        assert lookups == sum(comb(a.L, j) for j in range(r+1))
        cap = rng.randrange(1, n+1)
        got, paid = a.scan(center, r, cap)
        assert got == ids[:cap] and paid <= lookups
        nchecks += 1
    print("linked-list replacements", nchecks, "| capped and complete probes agree")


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
    # Uniform rejection from exactly 3 attempts, conditioned on success.
    for b in range(1, 18):
        base = 1 << (b-1).bit_length()
        hits = Counter(next((x for x in seq if x < b), -1)
                       for seq in product(range(base), repeat=3))
        assert hits[-1] == pow(base-b, 3) and hits[-1]*8 <= pow(base, 3)
        assert len({hits[j] for j in range(b)}) == 1
    print("integer weights", cases, "| capped uniform ranges 1..17")


def outcome(weights, heavy, U):
    hs = sorted(heavy)
    sums = list(accumulate(weights[i] for i in hs))
    sh = sums[-1] if hs else 0

    def decode(z):
        if z < sh:
            return hs[bisect_right(sums, z)]
        i, offset = divmod(z-sh, U)
        if i not in heavy and offset < weights[i]:
            return i
        return -1

    return sh + len(weights)*U, decode


def sampling():
    count = 0
    for weights in product((1, 2, 5), repeat=4):
        for flags in product((0, 1), repeat=4):
            heavy = {i for i, flag in enumerate(flags) if flag}
            for U in (max([1] + [w for i, w in enumerate(weights) if i not in heavy]), 7):
                total, decode = outcome(weights, heavy, U)
                histogram = Counter(decode(z) for z in range(total))
                assert histogram[-1] == total - sum(weights)
                assert [histogram[i] for i in range(4)] == list(weights)
                # Exactly two proposals, including the first rejected step.
                assert all(F(histogram[i]*(total+histogram[-1]), pow(total, 2)-pow(histogram[-1], 2))
                           == F(weights[i], sum(weights)) for i in range(4))
                count += 1
    print("proposal laws incl. empty lists", count)


def integrated():
    # Force the indexed path at a small size. All weights here are exact
    # integers, so the accepted-position counts can test the true law.
    rng = Random(6767)
    n, C, d, m = 64, 2, 3, 20
    x = (F(1),)*d
    low, tie = (F(-1),)*d, (F(0),)*d
    rows = [(tie, pow(-1, i)) for i in range(n)]
    tables = [Table(rows, rng) for _ in range(m)]
    k, u = ceil_root(pow(n, 13), 16), ceil_root(pow(n, 15)+1, 16)-1
    reports = large_hits = 0
    for step in range(32):
        i = (step // 2) % 8
        rows[i] = (x if step % 2 == 0 else low, pow(-1, i+step))
        for a in tables:
            a.replace(i, rows[i][0])
        scores = [score(x, key) for key, _ in rows]
        tips = [max(scores[rng.randrange(n)] for _ in range(ceil_root(n, 8)))
                for _ in range(2*m+1)]
        t = sorted(tips)[m]
        assert sum(s >= t for s in scores) >= k and sum(s > t for s in scores) <= u
        H = {j for j, s in enumerate(scores) if s > t + F(3, 4*C)}
        found = set()
        for a in tables:
            sig = a.query_sig(x, t, rng)
            visited, _ = a.scan(sig, radius(a.L, C), n+1)
            found.update(j for j in visited if scores[j] > t + F(3, 4*C))
        assert found == H
        large_hits += len(H)
        w = [weight(n, C, s, m) for s in scores]
        exact = [pow(F(n), int(C*(1+s))) for s in scores]
        assert w == [e*(1 << (2*m)) for e in exact]
        U = 2*ceil_root(pow(n, 3), 4)*weight(n, C, t, m)
        assert all(w[j] <= U for j in range(n) if j not in H)
        total, decode = outcome(w, found, U)
        assert total <= 9*ceil_root(pow(n, 15), 16)*sum(w)
        pos = 0
        for j in sorted(found):
            assert decode(pos) == decode(pos+w[j]-1) == j
            pos += w[j]
        for j in range(n):
            start = pos+j*U
            if j in found:
                assert decode(start) == decode(start+U-1) == -1
            else:
                assert decode(start) == decode(start+w[j]-1) == j
                if w[j] < U:
                    assert decode(start+w[j]) == -1
        v = [r[1] for r in rows]
        assert F(sum(ai*vi for ai, vi in zip(w, v)), sum(w)) == \
            sum(e*vi for e, vi in zip(exact, v))/sum(exact)
        reports += 1
    assert large_hits == 16
    print("indexed pilot/report/proposal states", reports, "| nonempty", large_hits)


def lower_gap():
    # Enumerate all acceptance patterns on four sampled strings, actual
    # message tables, and the normalized score of an individual replaced ID.
    count = 0
    for q in (1, 2, 4):
        C, n, R = 8*(q+1), 64, 4
        dummy = (F(0),)*q + (F(3, 4),)
        for messages in product(range(q), repeat=R):
            for accept in product((False, True), repeat=R):
                x, key = [], []
                for j, (msg, ok) in enumerate(zip(messages, accept)):
                    x.extend([1 if (ok if z == msg else (z+j) % 2) else -1
                              for z in range(q)] + [1])
                    key.extend([int(z == msg) for z in range(q)] + [0])
                assert len(x) <= pow((n-1).bit_length(), 2)
                e, ed = C*score(x, key), C*score(x, dummy*R)
                assert e == 8*(2*F(sum(accept), R)-1) and ed == 6
                if all(accept):
                    assert F(pow(n, int(e)), pow(n, int(e))+(n//2)*pow(n, 6)) == F(2*n, 2*n+1)
                    assert F(2*n, 2*n+1)-F(1, 10) > F(1, 2)
                else:
                    assert e <= 4
                    assert F(1, 1+pow(n, 2))+F(1, 10) < F(1, 2)
                count += 1
    for k, delta in product(range(1, 21), (F(1, 2), F(1, 20), F(1, 1000))):
        lam = F(1, 2*k)
        eta = lam*delta
        assert eta <= F(1, 4)
        assert eta/4 + max(1+lam*(k-1), 2-eta) == 2-3*eta/4 < 2-eta/2
    print("MA block gadgets", count, "| preprocessing tradeoffs", 60)


def median_gap():
    """Check an ambiguous proof as well as the two separated cases."""
    q, n, tests = 2, 64, 8
    C = 8*(q+1)
    key = (1, 0, 0)*tests
    dummy = (0, 0, F(3, 4))*tests
    half, tol = F(1, 2), F(1, 10)
    checked = 0
    for accepted in (6, 7, 8):
        x = tuple(a for j in range(tests) for a in (1 if j < accepted else -1, -1, 1))
        assert len(x) == len(key) == len(dummy) <= pow((n-1).bit_length(), 2)
        e, ed = C*score(x, key), C*score(x, dummy)
        assert e == 2*accepted-8 and ed == 6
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


def lifted_norm_bits():
    # The elementary pi<22/7 and ln(2)<3/4 bounds leave strict margins.
    assert 3/(8*F(22, 7)) > F(29, 256)
    assert 2*pow(F(23, 256), 2) > F(3, 4*64)

    def sign(a, b, c):
        """Sign of a+b*sqrt(c), with zero positive."""
        if b >= 0:
            return a >= 0 or a*a <= b*b*c
        return a >= 0 and a*a >= b*b*c

    for a, b, z in product(range(-8, 9), repeat=3):
        assert sign(a, b, z*z) == (a + b*abs(z) >= 0)
    # Exact binomial projection counts for the 2D sign comparison.
    length = 64
    dist = [(2*j-length, comb(length, j)) for j in range(length+1)]
    atom = F(comb(length, length//2), pow(2, length))
    for t, ideal in [(-2, 0), (-1, F(1, 3)), (0, F(1, 2)), (1, F(2, 3)), (2, 1)]:
        # The tested inner product is t/2.
        mass = sum(wa*wb for a, wa in dist for b, wb in dist
                   if (a >= 0) == sign(t*a, b, 4-t*t))
        p = F(mass, pow(2, 2*length))
        assert abs(p-ideal) <= F(4, isqrt(length))
        if t == -2:
            assert p == atom
        if t == 0:
            assert p == (1+pow(atom, 2))/2
        if t == 2:
            assert p == 1
    print("norm extension: exact radical signs", pow(17, 3), "| projection pairs", 5*pow(65, 2))


def top_lists():
    # Scores in units of 1/10, h=4 units, xi=8 units. All subsets
    # compatible with the coverage invariant are possible, without assuming monotone reports.
    cases = fills = reports = 0
    for scores in combinations_with_replacement((-10, -5, 0, 5, 10), 5):
        n = len(scores)
        for k in range(1, n):
            previous = [set()]
            for t in range(10, -11, -4):
                eligible = [i for i, s in enumerate(scores) if s > t]
                must = {i for i, s in enumerate(scores) if s > t+4}
                small = []
                for bits in product((0, 1), repeat=len(eligible)):
                    got = {i for i, bit in zip(eligible, bits) if bit}
                    if len(got) < k:
                        if must <= got:
                            small.append(got)
                        continue
                    for prev in previous:
                        chosen = set(sorted(prev | got, key=lambda i: (-scores[i], i))[:k])
                        assert len(chosen) == k
                        assert max(s for i, s in enumerate(scores) if i not in chosen) <= \
                            min(scores[i] for i in chosen) + 8
                        reports += 1
                previous = small
                if not small:
                    break
            for chosen in previous:
                chosen = chosen.copy()
                for i in range(k):
                    if len(chosen) < k:
                        chosen.add(i)
                assert len(chosen) == k and t == -10
                assert max(s for i, s in enumerate(scores) if i not in chosen) <= \
                    min(scores[i] for i in chosen) + 4
                fills += 1
            cases += 1
    assert reports and fills
    print("top-list tie patterns and k", cases, "| stopping pairs", reports, "| fills", fills)


def main():
    pilot_and_bits()
    enumeration()
    dynamic()
    arithmetic()
    sampling()
    integrated()
    lower_gap()
    median_gap()
    adaptive_obstruction()
    lifted_norm_bits()
    top_lists()
    print("PASS. Finite checks do not establish the asymptotic claims or the OV hypothesis.")


if __name__ == "__main__":
    main()
