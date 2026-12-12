#!/usr/bin/env python3
"""Exact finite certificates for the adaptive group-testing lower bound.

Python 3.9+, standard library.  Run with --fast to limit the restricted
strategy search to d <= 10. Both modes check the entire main certificate.
"""
import argparse
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb

K = 1152
P = Q(59, 200)
R = 1 - P
DEN = 10**8
C = 3962470
E = 2156000
# Pattern, guards, positive clauses, credit in units 1/DEN.
# Vertex names are single digits. F and X each have one vertex.
TABLE = (
    ('X', '0', '', 0),
    ('F', '', '', 5769773),
    ('P', '', '01', 10080940),
    ('T', '', '012', 10159782),
    ('A', '0', '01', 3646391),
    ('B', '0', '01 12', 6986618),
    ('J', '0', '012', 1277705),
    ('R', '', '01 12', 8592968),
    ('S', '', '012 03', 8366557),
    ('G', '02', '01 12', 2431617),
    ('H', '03', '01 12 23', 3239122),
    ('K', '0', '012 13', 2644160),
    ('L', '0', '01 123', 4753597),
    ('M', '0', '01 12 23', 9507388),
    ('U', '', '01 12 23', 15273679),
    ('V', '', '012 03 14', 10570604),
    ('a', '', '012 03 14 25', 9757118),
    ('e', '0', '012 13 24', 11493405),
    ('i', '0', '01 123 24', 5359461),
    ('j', '0', '01 12 23 34', 11241237),
)
W = {name: value for name, guards, edges, value in TABLE}
DELTA = Q(W['F'] - C, DEN)
BETA = Q(43, 100)
A = Q(288539, 100000)  # strictly less than 2 / ln(2)


def require(truth, detail):
    if not truth:
        raise AssertionError(detail)


def size(n):
    return bin(n).count('1')


def bits(n):
    while n:
        b = n & -n
        yield b
        n -= b


def subsets(u):
    m = u
    while m:
        yield m
        m = (m - 1) & u
    yield 0


def mask(s):
    return sum(1 << int(c) for c in s)


def patterns():
    for name, guards, edges, value in TABLE:
        n = int(max('0' + edges)) + 1
        yield name, ((1 << n) - 1, mask(guards), tuple(sorted(map(mask, edges.split()))))


BLOCK = dict(patterns())


# Lower bound on 1-h(x) + (K-1)D(x||q) - x*l0 - (1-x)*l1.
# Tangents are applied only to the terms of degree >= 4.
@lru_cache(None)
def tangent(j):
    z = Q(2*j - 10000, 10000)
    v = d = 0
    for i in range(2, 25):
        v += z**(2*i) / (2*i*(2*i-1))
        d += 2*z**(2*i-1) / (2*i-1)
    return v*A/2, d*A/2


def margin(lo, hi, l0, l1):
    t = min(hi, max(lo, Q(1, 2) + (l0-l1)/(2*A)))
    j = max(400, min(9600, round(10000*t)))
    v, d = tangent(j)
    a = Q(1, 2) + (l0-l1-d)/(2*A)
    dist = a - min(hi, max(lo, a))
    return (v + d*(Q(1, 2)-Q(j, 10000)) - (l0+l1)*Q(1, 2)
            - A*(a-Q(1, 2))**2 + A*Q(K-1, K)*dist**2)


# Bare guard labels may carry any exterior positive clauses. Reduce a
# touched group of patterns, retaining those bare labels as guards.
def join(acts):
    u = g = test = 0
    clauses = []
    for name, hit in acts:
        v, a, ed = BLOCK[name]
        offset = u.bit_length()
        g |= a << offset
        u |= v << offset
        test |= hit << offset
        clauses.extend(e << offset for e in ed)
    return u, g, tuple(sorted(clauses)), test


def branch(u, g, ed, test, positive):
    if positive:
        ed = ed + (test,)
    else:
        u &= ~test
        ed = tuple(e & u for e in ed)
    require(0 not in ed, 'empty clause')
    forced = sum({e for e in ed if size(e) == 1})
    u &= ~forced
    rem = set(e for e in ed if not e & forced)
    ed = tuple(sorted(e for e in rem if not any(e != f and f & e == f for f in rem)))
    return u, g & u, ed


def relabel(m, mapping):
    return sum(mapping[b] for b in bits(m))


def fingerprint(u, g, ed):
    # Canonicalise under permutations preserving guard flags and degrees.
    groups = {}
    for b in bits(u):
        kind = (bool(g & b), tuple(sorted(size(e) for e in ed if e & b)))
        groups.setdefault(kind, []).append(b)
    keys = sorted(groups)
    header = tuple((k, len(groups[k])) for k in keys)
    best = None
    for perm in product(*(permutations(groups[k]) for k in keys)):
        mapping = {b: 1 << i for i, b in enumerate(sum(perm, ()))}
        row = tuple(sorted(relabel(e, mapping) for e in ed))
        if best is None or row < best:
            best = row
    return header, best


LOOKUP = {fingerprint(*block): W[name] for name, block in BLOCK.items()}
MAX_N = max(size(u) for u, g, ed in BLOCK.values())


@lru_cache(maxsize=80000)
def credit(u, g, ed):
    """Choose a legal decomposition. A demoted edge stays in the law."""
    if not u:
        return 0
    comp = u & -u
    while True:
        old = comp
        for e in ed:
            if e & comp:
                comp |= e
        if old == comp:
            break
    if comp != u:
        return (credit(comp, g & comp, tuple(e for e in ed if e & comp))
                + credit(u ^ comp, g & ~comp, tuple(e for e in ed if not e & comp)))
    if not ed:
        return 0 if g else W['F']
    best = 0
    if size(u) <= MAX_N:
        for add in subsets(u ^ g):
            best = max(best, LOOKUP.get(fingerprint(u, g | add, ed), 0))
    for e in ed:
        best = max(best, credit(u, g | e, tuple(f for f in ed if f != e)))
    return best


def representatives():
    for key, (u, g, ed) in BLOCK.items():
        aut = []
        for perm in permutations(bits(u)):
            p = dict(zip(bits(u), perm))
            if relabel(g, p) == g and tuple(sorted(relabel(e, p) for e in ed)) == ed:
                aut.append(p)
        for s in sorted(subsets(u)):
            if s and not any(e & s == e for e in ed):
                if s == min(relabel(s, p) for p in aut):
                    yield key, s


@lru_cache(None)
def raw_counts(name, s):
    u, g, ed = BLOCK[name]
    out = {}
    for b in subsets(u):
        if all(b & e for e in ed):
            mass = P.numerator**size(b) * R.numerator**size(u ^ b)
            row = out.setdefault(b & g, [0, 0])
            row[0] += mass
            if not b & s:
                row[1] += mass
    return out


@lru_cache(None)
def upsets(g):
    # Represent upsets by bit masks on the Boolean cube.
    points = tuple(subsets(g))
    ind = {b: i for i, b in enumerate(points)}
    cover = [(ind[b], ind[b | v]) for b in points for v in bits(g ^ b)]
    return [tuple(b for i, b in enumerate(points) if codes >> i & 1)
            for codes in range(1, 1 << len(points))
            if all(not (codes >> i & 1) or codes >> j & 1 for i, j in cover)]


def interval(acts):
    # For a single block or up to three guards, take exact extrema over
    # exterior increasing events. For more guards use the product bound.
    u, g, ed, s = join(acts)
    if size(g) > 3:
        upper = Q(1)
        for act in acts:
            upper *= interval((act,))[1]
        return Q(0), upper
    data = {0: (1, 1)}
    off = 0
    for name, hit in acts:
        data = {x | y << off: (a*c, b*d)
                for x, (a, b) in data.items()
                for y, (c, d) in raw_counts(name, hit).items()}
        off += BLOCK[name][0].bit_length()
    vals = []
    for event in upsets(g):
        den = sum(data.get(z, (0, 0))[0] for z in event)
        if den:
            vals.append(Q(sum(data.get(z, (0, 0))[1] for z in event), den))
    return min(vals), max(vals)


def actual(acts):
    u, g, ed, test = join(acts)
    before = sum(W[k] for k, s in acts)
    loss = []
    for positive in (False, True):
        v, flags, after = branch(u, g, ed, test, positive)
        loss.append(Q(before - credit(v, flags, after) - C*size(u ^ v), DEN))
    lo, hi = interval(acts)
    return margin(lo, hi, *loss), loss, (lo, hi)


def generic(act):
    # New positive clause is exterior. Negative determinations are local.
    k, s = act
    u, g, ed = BLOCK[k]
    v, flags, after = branch(u, g, ed, s, False)
    x = W[k] - credit(v, flags, after) - C*size(u ^ v)
    y = W[k] - credit(u, g | s, ed)
    return interval((act,))[1], x, y


def product_rows(rows):
    prob = Q(1)
    x = y = 0
    for p, a, b in rows:
        prob *= p
        x += a
        y += b
    return prob, x, y


def check_small():
    require(len(BLOCK) == len(LOOKUP), 'repeated block')
    for k, (u, g, ed) in BLOCK.items():
        require(W[k] >= 0 and not g & ~u and all(e & ~u == 0 for e in ed), k)
        if k != 'F':
            require(W[k] <= C*size(u) + (E if k == 'P' else 0), ('cap', k))
    acts = tuple(representatives())
    require(all(1 <= size(hit) <= 3 for _, hit in acts), 'single-block hit size')
    rows = {a: generic(a) for a in acts}
    singles = [a for a in acts if size(a[1]) == 1]
    doubles = [a for a in acts if size(a[1]) == 2]
    triples = [a for a in acts if size(a[1]) == 3]
    histogram = [len(singles), len(doubles), len(triples)]
    require(histogram == [51, 51, 14] and len(rows) == 116,
            ('single-block hits', histogram, len(rows)))
    print('Single-block hits by size', histogram, 'total', len(rows))
    count = [0]*4
    free = ('F', 1)
    joined = []
    worst = (Q(1), ())
    def groups():
        for a in singles + doubles + triples:
            yield (a,)
        yield from combinations_with_replacement(singles, 2)
        yield from product(singles, doubles)
        yield from combinations_with_replacement(singles, 3)
    for group in groups():
        k = sum(size(a[1]) for a in group)
        if group == (free, free):
            continue
        count[k] += 1
        if k == 3:
            upper, x, y = product_rows(rows[a] for a in group)
            # A cheaper Pinsker certificate suffices far from balance.
            a, b = upper.numerator, upper.denominator
            if (2*a <= b and 4*b*b*K*A.denominator*max(x, y)
                    <= DEN*A.numerator*(K-1)*(b-2*a)**2):
                continue
            if margin(0, upper, Q(x, DEN), Q(y, DEN)) >= 0:
                continue
            joined.append(tuple(sorted(group)))
        z, losses, bounds = actual(group)
        require(z >= 0, ('local', group, losses, bounds, z))
        worst = min(worst, (z, group))
    require(count[1:] == [51, 1376, 26041], ('local coverage', count[1:]))
    expected = {tuple(sorted((free, free, (name, mask(vertex)))))
                for name, vertex in ('X0', 'F0', 'A1', 'J1', 'S1', 'G1', 'L2')}
    require(len(joined) == 7 and set(joined) == expected, ('joined triples', joined))
    print('Exact local cases by query size', count[1:], 'triple refinements', len(joined))
    require(worst[0] > 0, worst)
    return rows


def ceiling(a, b):
    return -(-a//b)


def check_chunks(rows):
    # The variable t is stored in hundredths. Check u <= R^(t/100)
    # separately for each touched block. Then sum t over the blocks.
    for act, (u, x, y) in rows.items():
        k = size(act[1])
        t = max(100*k, ceiling(100*x, 1820000), ceiling(100*y, 5800000))
        require(t <= 160*k and u**100 <= R**t, ('chunk', act, t))
    # In the auxiliary argument a hit on an isolated pair loses E.
    require(R/(1+R) <= R and (R/(1+R))**100 <= R**120
            and E*100 <= 1820000*120, 'auxiliary chunk')
    require(Q(58, 1000)*7*Q(8, 5) <= Q(7, 10), 'last chunk')
    root_upper = Q(24913, 25000)
    require(root_upper**100 >= R, 'root enclosure')
    cells = 0
    for k in range(4, 8):
        upper = R**k
        for i in range(100*k, 160*k):
            t = Q(i+1, 100)
            l0 = Q(182, 10000)*t + (Q(17, 10) if k == 7 else 0)
            l1 = Q(58, 1000)*t
            require(margin(0, upper, l0, l1) > 0, ('cell', k, i))
            upper *= root_upper
            cells += 1
    a = R/(1+R)
    e = Q(E, DEN)
    require(margin(a, a, e, e) > 0, 'auxiliary singleton')
    require(margin(0, R*a, 3*e, 3*e) > 0, 'auxiliary mixed')
    print('Chunk enclosures', cells)


def check_pair_threshold():
    # Both loss bounds are certified with Bernoulli's inequality.
    a = Q(1, 25)
    b = Q(3, 100)
    require(0 < DELTA < Q(1, 50), 'free bonus')
    require((4*(P-a))**50 > 2, 'positive contraction')
    require(2*R*a - Q(K, 4*(10*K-1)) >= b, 'finite population')
    require((2*(R**2+b))**25 > 2, 'negative contraction')
    require(10*K*DELTA <= 209 and P > a/K, 'transition cost')


def ln_bounds(x):
    require(0 < x <= 2, 'logarithm domain')
    v = (x-1)/(x+1)
    n = 36
    s = 2*sum(v**(2*i+1)/(2*i+1) for i in range(n))
    err = 2*abs(v)**(2*n+1) / ((2*n+1)*(1-v**2))
    return s-err, s+err


def check_constants():
    require(P.denominator == R.denominator and K == 1152, 'reference parameters')
    low, high = ln_bounds(Q(2))
    require(low > Q(69, 100) and A*high < 2, 'Pinsker constant')
    entropy = -(P*ln_bounds(P)[1]+R*ln_bounds(R)[1])/high
    require(entropy + DELTA > 2*P+BETA*R, 'slope')
    require(1+1/(1-BETA) == Q(157, 57), 'cutoff')
    require(R > Q(2, 3) and 2*P < R, 'mode comparison')
    for slope, start, power in [(Q(11, 4), 7000000, 29),
                                (Q(1377, 500), 90000000, 33),
                                (Q(27543, 10000), 420000000, 35)]:
        gap = 1 - (1-BETA)*(slope-1)
        require(slope < 3 and 48*start < 2**power, (slope, 'log'))
        require(gap*start > K//2*power + 209, (slope, 'entry'))
        require(gap*start*low > K//2, (slope, 'monotone'))
    require(3**100 > Q(3, 2)**270 and 3**100 < Q(3, 2)**271, 'classical cutoff')
    require(comb(27, 9) == 4686825 and 2**22 < comb(27, 9) <= 2**23, 'counting slack')


def check_isolated_pairs():
    """Independently enumerate all monotone exterior events on up to 4 bits."""
    @lru_cache(None)
    def depth(n, words):
        if len(words) == 1:
            return 0
        lower = (len(words)-1).bit_length()
        best = n-1
        for test in range(1, 1 << n):
            if best == lower:
                break
            left = tuple(b for b in words if not b & test)
            if not left or len(left) == len(words):
                continue
            right = tuple(b for b in words if b & test)
            if max(len(left), len(right)) > 1 << (best-2):
                continue
            best = min(best, 1 + max(depth(n, left), depth(n, right)))
        return best
    count = 0
    for m in range(5):
        # List increasing truth tables by adding a coordinate and
        # choosing nested zero and one sections.
        events = [0, 1]
        for j in range(m):
            events = [x | y << (1 << j) for x in events for y in events if x & y == x]
        for e in events:
            for d in range(1, m+2):
                full = tuple(b for b in range(1 << (m+2))
                             if size(b) == d and b & 3 and e >> (b >> 2) & 1)
                if not full:
                    continue
                reduced = tuple(b for b in range(1 << (m+1))
                                if size(b) == d-1 and e >> (b >> 1) & 1)
                require(depth(m+2, full) == 1+depth(m+1, reduced),
                        ('pair simulation', m, e, d))
                count += 1
    require(count == 602, ('isolated-pair coverage', count))
    print('Literal isolated-pair checks', count)
    depth.cache_clear()


def minimax_small(d, n):
    """Arbitrary queries, literal candidate supports, incidence orbits."""
    words = tuple(sum(1 << i for i in c) for c in combinations(range(n), d))
    full = (1 << len(words))-1
    positive = [0]
    for i in range(n):
        bit = sum(1 << j for j, word in enumerate(words) if word & (1 << i))
        positive.extend([m | bit for m in positive])

    @lru_cache(None)
    def can(f, h, cells):
        m = size(f)
        if m == 1:
            return True
        if m > 1 << h:
            return False
        frontier = [0]
        while frontier:
            fresh = []
            for t in frontier:
                for cell in cells:
                    left = cell & ~t
                    b = left & -left
                    if b <= t:
                        continue
                    test = t | b
                    neg = f & ~positive[test]
                    if not neg or neg == (f & ~positive[t]):
                        continue
                    k = size(neg)
                    if m-k > 1 << (h-1):
                        continue
                    if k <= 1 << (h-1):
                        split = tuple(v for u in cells for v in (u & test, u & ~test) if v)
                        if not can(f ^ neg, h-1, split):
                            continue
                        if can(neg, h-1, split):
                            return True
                    fresh.append(test)
            frontier = fresh
        return False

    cells = ((1 << n)-1,)
    h = 3*d-1
    require(not can(full, h-1, cells), ('lower', d, n))
    require(can(full, h, cells), ('upper', d, n))
    can.cache_clear()
    return h


def nested_search(limit):
    # n includes all still undetermined labels. t triples and at most
    # one active group of size a in {4,5}. Resolve a newly positive
    # pair immediately, including one left over by a split.
    infeasible = -1000  # ignored in max

    def pair(m, d, t, a):
        # m includes the pair, which needs its own defective.
        if d > m or d < 1 + t + int(a != 0):
            return infeasible
        if d == m:
            return 0
        # Testing one member either frees its mate or fixes both labels.
        return 1+max(cost(m-1, d-1, t, a), cost(m-2, d-1, t, a))

    @lru_cache(None)
    def cost(n, d, t, a):
        if d > n or d < t + int(a != 0):
            return infeasible
        if d == n or not d:
            return 0
        u = n-3*t-a
        options = []
        if u:
            options.append(max(cost(n-1, d, t, a), cost(n-1, d-1, t, a)))
        if u >= 2:
            options.append(max(cost(n-2, d, t, a), pair(n, d, t, a)))
        if u >= 3 and d > t + int(a != 0):
            options.append(max(cost(n-3, d, t, a), cost(n, d, t+1, a)))
        if not a and d > t:
            for k in range(4, min(u, 5)+1):
                options.append(max(cost(n-k, d, t, 0), cost(n, d, t, k)))
        if t:
            options.append(max(pair(n-1, d, t-1, a), cost(n-1, d-1, t-1, a)))
            options.append(max(cost(n-3, d-1, t-1, a), pair(n, d, t-1, a)))
        if a:
            def occupied(m, k):
                if k == 1:
                    return cost(m-1, d-1, t, 0)
                if k == 2:
                    return pair(m, d, t, 0)
                if k == 3:
                    return cost(m, d, t+1, 0)
                return cost(m, d, t, k)
            for k in range(1, a):
                options.append(max(occupied(n, k), occupied(n-k, a-k)))
        return 1+min(options)

    for d in range(1, limit+1):
        for j in range(4):
            require(cost(3*d+j, d, 0, 0) == 3*d-1+j//2, ('block search', d, j))
    states = cost.cache_info().currsize
    expected = {10: 3575, 50: 321488}
    if limit in expected:
        require(states == expected[limit], ('restricted states', limit, states))
    print('Restricted search through d =', limit, 'states', states)
    cost.cache_clear()


def width_graph():
    """Build the OR-clause transition graph with five active sites."""
    @lru_cache(None)
    def canonical(es):
        used = 0
        for e in es:
            used |= e
        if not used:
            return ()
        cols = {}
        for b in bits(used):
            kind = tuple(sorted(size(e) for e in es if e & b))
            cols.setdefault(kind, []).append(b)
        best = None
        for perm in product(*(permutations(cols[k]) for k in sorted(cols))):
            mapping = {b: 1 << i for i, b in enumerate(sum(perm, ()))}
            row = tuple(sorted(relabel(e, mapping) for e in es))
            if best is None or row < best:
                best = row
        return best

    edges = [()]
    index = {(): 0}
    graph = []
    u = (1 << 5)-1
    for es in edges:  # extends the list until it is closed under both answers
        m = max(es, default=0).bit_length()
        hits = [size(b) for b in subsets((1 << m)-1) if all(e & b for e in es)]
        tau = min(hits)
        moves = set()
        for test in range(1, u+1):
            j = test >> m
            if j & (j+1) or any(e & test == e for e in es):
                continue
            step = [m+size(j)]
            for positive in (False, True):
                v, flags, child = branch(u, 0, es, test, positive)
                code = canonical(child)
                if code not in index:
                    index[code] = len(edges)
                    edges.append(code)
                goods = 0 if positive else size(test)
                step.extend((size(u ^ v)-goods, goods, index[code]))
            moves.add(tuple(step))
        if m == 5:
            # A fresh singleton disappears before active width is measured.
            i = index[es]
            moves.add((6, 0, 1, i, 1, 0, i))
        graph.append((m, tau, hits.count(tau), tuple(sorted(moves))))
    # A proper positive split without deletions reduces the number
    # of unrestricted assignments, even if the active support shrinks.
    mass = [sum(all(e & b for e in es) for b in subsets(u)) for es in edges]
    for i, (_, _, _, moves) in enumerate(graph):
        for used, a, b, j, c, e, k in moves:
            require(0 < b and e == 0 and max(a+b, c+e) <= 5, 'width shifts')
            require(c or mass[k] < mass[i], 'topological order')
    return graph, sorted(range(len(graph)), key=mass.__getitem__)


def width_check():
    graph, order = width_graph()
    transitions = sum(len(row[3]) for row in graph)
    require(len(graph) == 180 and transitions == 1713, 'unanticipated transition graph')
    extra = [(i, move) for i, (_, _, _, moves) in enumerate(graph)
             for move in moves if move[0] > 5]
    expected = [(i, (6, 0, 1, i, 1, 0, i))
                for i, (m, _, _, _) in enumerate(graph) if m == 5]
    require(len(extra) == 160 and extra == expected, ('fresh singleton coverage', len(extra)))
    table = {}
    for d in range(6):
        for g in range(21):
            n = d+g
            row = [-1]*len(graph)
            table[d, g] = row
            for i in order:
                m, tau, num, moves = graph[i]
                if n < m or d < tau:
                    continue
                if not g or (d == tau and num == 1):
                    row[i] = 0
                    continue
                best = n
                for used, a, b, j, c, e, k in moves:
                    if used > n:
                        break
                    if a > d or b > g or c > d:
                        continue
                    x, y = table[d-a, g-b][j], table[d-c, g-e][k]
                    if min(x, y) >= 0:
                        best = min(best, 1+max(x, y))
                require(best < n, ('missing split', d, g, i))
                row[i] = min(3*d, best)

    def bound(d, g, i):
        if min(d, g) < 0:
            return -1
        if d <= 5:
            return table[d, min(20, g)][i]
        if not g:
            return 0
        s = g-2*d
        if s <= -8:
            return d+g-1
        return 3*(d-5)+table[5, min(20, 10+s)][i]

    checked = 0
    for d in range(13):
        for g in range(49):
            n = d+g
            if d and g and g <= 2*d+3:
                require(bound(d, g, 0) == block_bound(d, g), ('width root', d, g))
            for i, (m, tau, num, moves) in enumerate(graph):
                z = bound(d, g, i)
                if d < tau or m > n:
                    require(z < 0, 'width feasibility')
                    continue
                if not g or (d == tau and num == 1):
                    require(z == 0, 'width leaf')
                    continue
                require(0 < z < n, ('width range', d, g, i))
                for used, a, b, j, c, e, k in moves:
                    if used > n:
                        break
                    x = bound(d-a, g-b, j)
                    y = bound(d-c, g-e, k)
                    if min(x, y) < 0:
                        continue
                    require(z <= 1+max(x, y), ('width split', d, g, i, j, k))
                    checked += 1
    require(checked == 852699, 'width coverage')
    print('Width five', len(graph), 'states,', transitions, 'transitions,',
          len(extra), 'extra fresh singletons, Bellman inequalities', checked)
    return bound


def block_bound(d, h):
    if not d:
        return 0
    return min(d+h-1, 2*d+h//2-1, 3*d)


def block_inequalities():
    # The breakpoints are h=1 and h-2*d=0,1,2. For d>=2
    # all differences are affine on the resulting intervals.
    for d in range(8):
        for h in range(1, 24):
            v = block_bound(d, h)
            inc = block_bound(d, h+1)-v
            require(inc in (0, 1), ('unit increment', d, h))
            require((inc == 0) == (not d or h == 2*d or h >= 2*d+2), 'plateau')
            if h >= 2:
                require(v <= 1+block_bound(d, h-1), 'one good')
            if not d:
                continue
            if h == 1:
                require(v <= 1+block_bound(d-1, h), 'one defective')
            if h <= 2*d+1:
                require(v <= 2+block_bound(d-1, h), 'fresh pair positive')
            else:
                require(v <= 1+block_bound(d, h-2), 'fresh pair negative')
            if h >= 2:
                require(v <= 3+block_bound(d-1, h-1), 'fresh large positive')
            if h <= 2*d:
                require(v == d+h-1, 'dense')
            if h == 2*d+1:
                require(v == d+h-2, 'boundary')


def pair_control(d, n, cutoff, broken=False):
    """Run a concrete individual / pair tree on every support."""
    seen = set()
    for supp in combinations(range(n), d):
        defective = set(supp)
        transcript = []
        pending = list(range(n))
        left = d
        while left and left < len(pending):
            if len(pending) <= 3*left:
                i = pending.pop(0)
                value = int(i in defective)
                transcript.append(value)
                left -= value
            else:
                a, b = pending[:2]
                yes = int(a in defective or b in defective)
                transcript.append(yes)
                if not yes:
                    del pending[:2]
                else:
                    # The mutation repeats the pair instead of splitting it.
                    value = yes if broken else int(a in defective)
                    transcript.append(value)
                    del pending[:1 if value else 2]
                    left -= 1
        path = tuple(transcript)
        if len(path) > cutoff or path in seen:
            return False
        seen.add(path)
    return len(seen) == comb(n, d)


def negative_controls(bound):
    # Replacing the positive pair cost by a single test at the boundary fails.
    require(block_bound(9, 18) > 1+block_bound(8, 18), 'lost pair debit')
    require(2*(1-BETA) > 1, 'slope must stop before three')
    for d in range(1, 5):
        n = 3*d+1
        require(pair_control(d, n, n-2), 'constructive control')
        require(not pair_control(d, n, n-3), 'depth truncation survived')
        require(not pair_control(d, n, n-2, True), 'mutated pair survived')
        require(bound(d, 2*d+1, 0) < n-1, 'threshold leakage')
    # On a fresh triple, dropping the positive replacement loses W[T].
    z, (x, y), (lo, hi) = actual((('F', 1),)*3)
    require(z > 0 and lo == hi == R**3, 'triple')
    # At x_actual = q the divergence vanishes. Use a rigorous upper
    # bound on 1-h(q) to witness a genuine violation after the mutation.
    max_deficit = 1+(lo*ln_bounds(lo)[1]+(1-lo)*ln_bounds(1-lo)[1])/ln_bounds(Q(2))[1]
    require(lo*x+(1-lo)*(y+Q(W['T'], DEN)) > max_deficit, 'retirement mutation')
    # On a mixed pair, replacing the guarded edge by two bare guards
    # fails at a genuinely attainable q (take the old guard unconstrained).
    q = R**2
    cost = q*Q(W['F']-2*C, DEN)+(1-q)*Q(W['F'], DEN)
    deficit = 1+(q*ln_bounds(q)[1]+(1-q)*ln_bounds(1-q)[1])/ln_bounds(Q(2))[1]
    require(cost > deficit, 'guard mutation')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fast', action='store_true')
    args = parser.parse_args()
    check_constants()
    check_pair_threshold()
    block_inequalities()
    check_isolated_pairs()
    for d in range(1, 5):
        vals = [minimax_small(d, 3*d+j) for j in (0, 1)]
        print('M for d =', d, 'at 3d and 3d+1', *vals)
    check_chunks(check_small())
    bound = width_check()
    negative_controls(bound)
    nested_search(10 if args.fast else 50)
    print('PASS')


if __name__ == '__main__':
    main()
