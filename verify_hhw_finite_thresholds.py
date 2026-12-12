#!/usr/bin/env python3
"""Exact finite certificates for the finite-threshold adaptive group testing lower bound in main.tex. Python 3.9, standard library only."""
import ast
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product, combinations_with_replacement
from pathlib import Path


class Invalid(Exception):
    pass


def need(test, message):
    if not test:
        raise Invalid(message)


mutations = []


def reject(name, function):
    try:
        function()
    except Invalid:
        mutations.append(name)
        return
    raise Invalid(('mutation accepted', name))


def audit():
    entries = list(ast.walk(ast.parse(Path(__file__).read_text(encoding='utf-8'))))
    names = {'float', 'complex', 'eval', 'exec', '__import__'}
    counts = (sum(isinstance(t, ast.Assert) for t in entries),
              sum(isinstance(t, ast.Div) for t in entries),
              sum(isinstance(t, ast.Constant) and
                  type(t.value).__name__ in ('float', 'complex') for t in entries),
              sum(isinstance(t, ast.Call) and
                  (getattr(t.func, 'id', '') in names or
                   getattr(t.func, 'attr', '') in names) for t in entries))
    need(counts == (0, 0, 0, 0), 'syntax')
    print('AST', *counts)


def pop(x):
    return bin(x).count('1')


def bits(x):
    while x:
        b = x & -x
        yield b
        x -= b


def ln(x):
    need(1 <= x <= 2, 'log argument')
    t = Q(x-1, x+1)
    y = 2*sum(Q(t**(2*j+1), 2*j+1) for j in range(40))
    return y, y+Q(2*t**81, 81*(1-t*t))


LN = ln(2)
UNIT = 10**31


def log2(x):
    need(x > 0, 'log domain')
    x = Q(x)
    k = 0
    while x < 1:
        k -= 1
        x *= 2
    while x >= 2:
        k += 1
        x *= Q(1, 2)
    l, h = ln(x)
    return k+Q((l*UNIT)//LN[1], UNIT), k+Q(1+(h*UNIT)//LN[0], UNIT)


def enclose(x, lo, hi, name):
    need(lo < x[0] <= x[1] < hi, name)


def cutoff_test(p):
    t = log2(4*(1-(1-p)**3)-1)
    v = Q(p, 2-p)
    return t[0]+v, t[1]+v


L = Q(196777, 10**6)
R = Q(1985, 10**4)
PL = Q(196777320036737985, 10**18)
PH = PL+Q(1, 10**18)
AL = Q(332, 1000)
AH = Q(346, 1000)


def root(lo, hi):
    need(L < lo < hi < R and cutoff_test(lo)[1] < 0 < cutoff_test(hi)[0],
         'cutoff bracket')


def lines(lo, hi):
    a, A = -log2(hi)[1], -log2(lo)[0]
    b, B = -log2(1-lo)[1], -log2(1-hi)[0]
    return ((a, A), (b, B), (1+Q(a-1, 1-b), 1+Q(A-1, 1-B)),
            (1-Q(1-b, a-1), 1-Q(1-B, A-1)), (a+2*b, A+2*B))


def parameters():
    root(PL, PH)
    reject('root shifted', lambda: root(PH, 2*PH-PL))
    reject('root left', lambda: root(2*PL-PH, PL))
    floors = (2345364145328, 316128088785, 2967275045612, 491682669268,
              2977620322898)
    for interval, base in zip(lines(PL, PH), floors):
        enclose(interval, Q(base, 10**12), Q(base+1, 10**12), 'reported digit')
    enclose(lines(PL, PH)[2], Q(29672750456129, 10**13), Q(29672750456130, 10**13),
            'cutoff tail')
    a, b, c, beta, at3 = lines(L, R)
    enclose(a, 2+AL, 2+AH, 'price range')
    enclose(b, Q(316, 1000), Q(32, 100), 'good range')
    enclose(beta, Q(48, 100), Q(1, 2), 'slope range')
    need(1+Q(3, 2)*(-log2(Q(2063, 10000))[1]-1) > Q(29157, 10000),
         'ordinary triple comparison')
    m = Q(206299474015900, 10**15)
    n = m+Q(1, 10**15)
    need((1-m)**3 > Q(1, 2) > (1-n)**3, 'triple root')
    enclose(lines(m, n)[2], Q(29157819279, 10**10), Q(29157819280, 10**10),
            'triple-only cutoff')
    need(8*Q(19, 100)*Q(81, 100)**2 < 1 < 8*L*(1-L)**2, 'golden point')
    print('p* between', PL.numerator*(10**18//PL.denominator),
          'and', PH.numerator*(10**18//PH.denominator), 'over', 10**18)
    print('c* in (2.967275045612, 2.967275045613), boundary coefficient in'
          ' (2.977620322898, 2.977620322899)')


def ceil_div(a, b):
    return -((-a)//b)


def power_up(n, k, s):
    out = s
    while k:
        if k & 1:
            out = ceil_div(out*n, s)
        n = ceil_div(n*n, s)
        k //= 2
    return out


@lru_cache(None)
def invroot2(k):
    # Return a rational upper bound on 2^(-1/k).
    s = 10**22
    a, b = 0, s
    while b-a > 1:
        mid = (a+b)//2
        if 2*power_up(mid, k, s) < s:
            a = mid
        else:
            b = mid
    b += 10**6
    need(2*b**k > s**k, 'root upper bracket')
    return Q(b, s)


def finite_bonus(p, k):
    need(PH <= p and 128*p**3 <= 1 and k >= 2, 'finite parameters')
    z = 1-Q(p, 2-p)*(1-invroot2(k))
    s = 10**24
    upper = power_up(ceil_div(z.numerator*s, z.denominator), k, s)
    need(Q(upper, s) < 4*(1-(1-p)**3)-1, 'finite triple bonus')


def threshold(p, k, c, d):
    finite_bonus(p, k)
    beta = lines(p, p)[3][0]
    gap = 1-(1-beta)*(c-1)
    need(d > 0 and gap*d >= 4+(k+1)*(2+Q(log2(4*d)[1], 2)), 'threshold')
    need(2*d*gap*LN[0] > k+1, 'monotonicity')


ROWS = ((285, 100, 198150, 2, 480),
        (290, 100, 198150, 2, 920),
        (293, 100, 198150, 2, 1950),
        (295, 100, 198150, 2, 6500),
        (2955, 1000, 198150, 2, 14200),
        (296, 100, 197650, 3, 37500),
        (2965, 1000, 197000, 12, 310000),
        (2967, 1000, 196800, 120, 25000000),
        (296725, 100000, 196780, 1024, 3800000000),
        (296727, 100000, 196778, 4096, 137000000000))


def thresholds():
    for num, den, pm, k, d in ROWS:
        threshold(Q(pm, 10**6), k, Q(num, den), d)
    reject('threshold cut', lambda: threshold(Q(19815, 10**5), 2, Q(295, 100), 6400))
    reject('finite exponent', lambda: finite_bonus(Q(197, 1000), 10))
    reject('finite probability', lambda: finite_bonus(Q(19678, 10**5), 120))
    print('Finite thresholds verified', len(ROWS))


def entropy_tests():
    r = 1-L
    need(Q(r-r**3, 1-r**3) < Q(592, 1000), 'one-point miss')
    need(Q(L*r*r, 1-r**3) < Q(27, 100), 'two-point miss')
    v = Q(L, 2-L)
    lower = -2*log2(1-v*(1-invroot2(2)))[1]
    need(lower > Q(93, 1000), 'discounted double')
    need(Q(R, 2-R)*LN[1] < Q(8, 100), 'finite loss constant')
    need(-log2(1-r**3)[0]-1 < Q(54, 1000), 'target reward')
    need(Q(2, LN[1]) > Q(288, 100), 'curvature')
    def small(j, t, q, reward):
        # 2.88 ((x-1/2)^2 + 2 (x-q)_+^2) + t x.
        a = Q(288, 100)
        x = Q(a*(1+4*q)-t, 6*a)
        need(q < x < 1, 'quadratic minimizer')
        need(a*((x-Q(1, 2))**2+2*(x-q)**2)+t*x >= j*reward,
             'small probe')
    b = Q(54, 1000)
    small(2, Q(186, 1000), Q(36, 100), b)
    for j in (1, 2):
        small(j, 0, Q(27, 100)*Q(592, 1000)**(j-1), b)
    for j in (3, 4, 5):
        small(j, 0, Q(592, 1000)**j, b)
    def six(q):
        need(1-log2(Q(9, 8))[1]-2*log2(1+3*q)[1] > 6*b, 'batch of six')
    six(Q(592, 1000)**6)
    reject('double credit lost', lambda: small(2, 0, Q(36, 100), b))
    reject('batch miss inflated', lambda: six(Q(1, 10)))
    need(Q(PL, 2-PL) > Q(109, 1000), 'limiting double')
    # Actual exterior test on one fresh position at the golden parameter.
    g = Q(190983, 10**6)
    h = g+Q(1, 10**6)
    need(8*g*(1-g)**2 < 1 < 8*h*(1-h)**2, 'golden bracket')
    ql = Q((1-h)*((1-h)-(1-h)**3), 1-(1-h)**3)
    qh = Q((1-g)*((1-g)-(1-g)**3), 1-(1-g)**3)
    need(Q(48, 100) < ql < qh < Q(49, 100), 'golden transcript range')
    x = Q(48, 100)
    slack = 1+x*log2(x)[1]+(1-x)*log2(1-x)[1]
    need(slack+qh*Q(h, 2-h) < Q(54, 1000) and
         -log2(1-(1-h)**3)[1]-1 > Q(87, 1000), 'golden obstruction')
    print('Entropy, double tilt, one through six marked triples and golden probe checked')


def recurrence():
    p, r = L, 1-L
    w = [Q(1), 2*(1-r*r)]
    for _ in range(4):
        w.append(2*p*w[-1]+4*p*r*w[-2])
    need(w[1] > Q(709, 1000) and w[2] > Q(911, 1000)
         and w[3] > Q(807, 1000) and min(w[4:]) > Q(862, 1000)
         and 2*p+4*r*p > 1, 'long path recursion')
    need(min(w[2:])**3*2 > 1, 'pure paths and cycles')
    need(p*(2-p)**2 > Q(799, 1000)**2, 'one-edge pendant')
    need(2*Q(807, 1000)**3 > 1, 'long pendant price')
    need(2*(1-r**4) > 1, 'isolated quartet')
    # W_i times 2^(alpha/2) exceeds each long port price.
    for mass, price in ((911, 954), (807, 898), (862, 928)):
        need(mass*1000 >= price*price and 2*mass**6 > price**6, 'path factors')
    need(2*1000**9 > 1080**9, 'full triple factor')
    def f(q):
        return Q(r*(1-q), 1-r*q)
    z = Q(r*(1-r*r), 1-r**3)
    need(f(r) < Q(446, 1000) and f(z) < Q(626, 1000), 'short port zeros')
    need(f(f(r)) < Q(694, 1000) and f(f(f(z))) < Q(618, 1000),
         'length two and three zeros')
    need(f(f(f(r))) < Q(556, 1000), 'loop length three')
    need(f(f(f(f(r)))) < Q(645, 1000) and f(Q(645, 1000)) > Q(59, 100)
         and f(Q(59, 100)) < Q(645, 1000) and f(f(f(z))) > Q(59, 100),
         'invariant interval')
    need(z < Q(592, 1000) and 2*(1-r**3) > Q(963, 1000), 'naked leaf')
    return w


# Lower factors and upper zero bounds in thousandths.
PORTS = {'0': (1000, 804), 'N': (963, 592), 'P': (799, 446),
         'B': (816, 446), 'E': (869, 626), '2': (954, 694),
         '3': (898, 618), '4': (928, 645)}


def ports(table, full=1080):
    need(Q(table['B'][0]*table['E'][0], 10**6) <= 2*(1-(1-L)**2),
         'bridge budget')
    count = 0
    def test(labels, gain):
        a, b = 2*gain, Q(1)
        for f, q in labels:
            a *= Q(f, 1000)
            b *= Q(q, 1000)
        need(a*(1-b) > 1, ('port product', labels))
    for row in combinations_with_replacement(sorted(table), 3):
        if row == ('0',)*3:
            continue
        gain = Q(full, 1000) if set(row) <= set('PBE') else Q(1)
        test([table[x] for x in row], gain)
        count += 1
    for other in table.values():
        for factor in ((709, 0), (911, 694), (807, 556), (862, 645)):
            test((factor, table['0'], other), Q(1))
            count += 1
    need(count == 151, 'port coverage')
    return count


def port_tests():
    recurrence()
    total = ports(PORTS)
    reject('unfunded bridge', lambda: ports(dict(PORTS, E=(871, 626))))
    reject('unpriced star', lambda: ports(PORTS, 1000))
    reject('inflated long zero', lambda: ports(dict(PORTS, **{'3': (898, 700)})))
    print('Path recursion and local normalized products', total)


def secondary_barrier():
    lo = Q(198425131496024, 10**15)
    hi = lo+Q(1, 10**15)
    need(PH < lo < hi < R and 128*lo**3 < 1 < 128*hi**3, 'secondary root')
    enclose(lines(lo, hi)[2], Q(29581661820, 10**10), Q(29581661821, 10**10),
            'secondary cutoff')
    y = -log2(8*hi**2*(3-2*hi))[1]
    base = Q(1, 3)-log2(1-lo)[1]
    need(y > Q(28, 100) and base > Q(65, 100) and base+2*y > 1, 'center misses')
    need(5*Q(1, 3)-4*Q(1, 6) == Q(1, 3)+4*Q(1, 6) == 1, 'dual equality')
    finite_bonus(lo, 2)
    branch_arithmetic(Q(1, 3), Q(0), Q(1, 3))
    print('Path-charge ceiling and equality verified')


def branch_arithmetic(alpha, double, short):
    # Maximum increments in units of alpha after old clause accounting.
    need(Q(1, 3) <= alpha < Q(35, 100) and 0 <= double <= short <= Q(1, 2),
         'allowed charges')
    for z in (Q(0), alpha):
        b = Q(1-z, 2)
        need(z*(3-double) <= 1, 'central two triples')
        need(z*(1+Q(3, 2)) <= 1, 'central at most three')
        need(z*(1+Q(3, 2)+short) <= 1, 'pair and triple')
        need(z*(2+2*short) <= 1, 'two pairs')
        need(z+b+z*(1+short-Q(1, 2)) <= 1, 'forced mate')
        need(b+z <= 1 and 2*b+z <= 1, 'shrinkage')
        need(z*(1+Q(1, 2)) <= 1, 'pair inside triple')
        need(2*b <= 1 and b >= 0, 'free pair')
        need(z*(1+Q(1, 2)+short) <= 1, 'pendant cut')
    need((1+alpha)**2 < 2 and Q(52, 100)-1+Q(1, 4) < 0
         and 2*alpha < 1, 'slope spacing')


def prices():
    branch_arithmetic(AH, Q(1, 8), Q(1, 3))
    reject('missing double charge', lambda: branch_arithmetic(AH, 0, Q(1, 3)))
    reject('undercharge central cut', lambda: branch_arithmetic(AH, Q(1, 12), Q(1, 3)))
    reject('excess short charge', lambda: branch_arithmetic(AH, Q(1, 8), Q(1, 2)))
    # Interrupt at the first visit to a mode, even inside a round.
    need(log2(Q(2, 2-R))[1] < Q(16, 100), 'interrupted pair cost')
    need(Q(9, 8)+AH+4*Q(16, 100)+1 < 4, 'rounding budget')
    need(Q(1, 2)-Q(3, 2)*R > Q(1, 5) and 6*Q(1, 5) > 1+R, 'initial mode gap')
    need(Q(155, 100)*5 < 4+3*2, 'initial small layer')
    print('High prices, interpolation and mode bounds verified')


def systems(n, sizes, repeats):
    edges = [e for e in range(1, 1 << n) if pop(e) in sizes]
    def visit(start, h, once, twice):
        yield h
        for i in range(start, len(edges)):
            e = edges[i]
            if e & twice:
                continue
            yield from visit(i+int(not repeats), h+(e,), once | e,
                             twice | (e & once))
    yield from visit(0, (), 0, 0)


def layers():
    def interlace(a, b):
        return (all(b[i]*a[i+1] <= b[i+1]*a[i] for i in range(len(a)-1))
                and all(b[i+1]*a[i+1] >= b[i+2]*a[i] for i in range(len(a)-2)))
    count = transitions = 0
    for n in range(1, 6):
        w = tuple(pop(i) for i in range(1 << n))
        weights = [197**i*803**(n-i) for i in range(n+1)]
        def mode(r):
            mass = [w*z for w, z in zip(weights, r)]
            peak = max(mass)
            need(sum(mass)**2 <= 16*n*peak**2, 'mode mass')
            return mass.index(peak)
        def ranks(h):
            r = [0]*(n+1)
            for i, j in enumerate(w):
                if all(i & e for e in h):
                    r[j] += 1
            return r
        for h in systems(n, range(1, n+1), False):
            r = ranks(h)
            j = mode(r)
            need(all(r[i]*r[i] >= r[i-1]*r[i+1] for i in range(1, n)), 'layer shape')
            for i in range(len(h)):
                parent = ranks(h[:i]+h[i+1:])
                need(interlace(parent, r), 'single addition')
                need(0 <= j-mode(parent) <= 1, 'mode motion')
                transitions += 1
            count += 1
    # K(1,3) in a fixed intersection-union group and a degree-three mean reversal.
    valid = [x for x in range(16) if all(x & e and (15-x) & e for e in (3, 5, 9))]
    need(sorted(map(pop, valid)) == [1, 3], 'degree-three marking failure')
    need(not interlace([0, 1, 3, 1], [0, 1, 2, 1]), 'degree-three interlacing failure')
    join = [e for e in range(1 << 10) if pop(e) == 2 and e & ~7]
    sizes = [0]*11
    for x in range(1 << 10):
        if all(e & x for e in join):
            sizes[pop(x)] += 1
    need(sizes == [0]*7+[1, 3, 10, 1] and 3*3 < 10, 'general failure')
    print('Layer profiles', count, 'single-clause comparisons', transitions)


# H is a sorted tuple of bit masks. A repeated pair counts twice.
@lru_cache(5000)
def profile(h):
    pairs = [e for e in h if pop(e) == 2]
    tris = [e for e in h if pop(e) == 3]
    need(len(pairs)+len(tris) == len(h), 'clause arity')
    degree = {}
    for e in h:
        for v in bits(e):
            degree[v] = degree.get(v, 0)+1
            need(degree[v] <= 2, 'incidence cap')
    around = {}
    premium = 0
    isolated = []
    while pairs:
        first = pairs.pop()
        support, size = first, 1
        while True:
            for j, e in enumerate(pairs):
                if e & support:
                    support |= pairs.pop(j)
                    size += 1
                    break
            else:
                break
        if pop(support) == size:
            premium += 24
        else:
            need(pop(support) == size+1, 'path')
            free = sum(degree[v] == 1 for v in bits(support))
            premium += 12*free
            if size == 1 and free == 2:
                isolated.append(first)
        for v in bits(support):
            around[v] = size
    waiting = []
    for e in tris:
        p = [v for v in bits(e) if v in around]
        if (len(p) == 3 and all(around[v] == 1 for v in p) and
                not any(pop(q) == 2 and q & e == q for q in h)):
            premium += 8
        if len(p) == 2:
            waiting.append(e ^ p[0] ^ p[1])
    premium += 3*sum(waiting.count(v) == 2 for v in set(waiting))
    need(0 <= premium <= 24*len(h), 'charge range')
    return premium, tuple(isolated)


def high_check(h, query):
    # Select a response by structure and certify it at both ends.
    g = list(h)
    dd = dg = 0
    touched = [(v, [e for e in h if e & v]) for v in bits(query)]
    touched.sort(key=lambda z: -len(z[1]))
    x, incident = touched[0]
    name = ''
    if len(incident) == 2:
        dd = 1
        g = [e for e in h if not e & x]
        name = 'center'
    elif len(touched) == 1:
        dg = 1
        if incident and pop(incident[0]) == 2:
            dd = 1
            g = [e for e in h if not e & (incident[0] ^ x)]
        else:
            g = [e & ~x for e in h]
        name = 'singleton'
    elif len(touched) >= 3:
        g.append(sum(row[0] for row in touched[:3]))
        name = 'triple'
    elif not touched[1][1] and (not incident or pop(incident[0]) == 3):
        dg = 2
        g = [e & ~query for e in h]
        name = 'with free'
    elif len(incident) == 1 and (incident[0] & query) == query:
        g.remove(incident[0])
        g.append(query)
        name = 'inner pair'
    else:
        g.append(query)
        name = 'pair'
        if profile(tuple(sorted(g)))[0] > profile(h)[0]:
            need(all(inc and pop(inc[0]) == 3 for v, inc in touched), 'paid pair')
            dg = 2
            g = [e & ~query for e in h]
            first = [tuple(sorted(e & ~v for e in h)) for v, inc in touched]
            choices = [profile(mid)[0] for mid in first]
            need(min(choices) <= profile(h)[0], 'free first shrink')
            name = 'two shrinks'
    cost, _ = profile(h)
    post, iso = profile(tuple(sorted(g)))
    for e in iso:
        g.remove(e)
    left = list(h)
    inserted = 0
    for e in g:
        if e in left:
            left.remove(e)
        else:
            inserted += 1
    need(dd+len(iso)+inserted <= 5 and dg <= 2 and -6 <= len(g)-len(h) <= 1,
         'move sizes')
    for k in (Q(1, 2), Q(52, 100)):
        drift = len(h)-len(g)-dd-len(iso)+k*dg
        need(-1 <= drift <= Q(152, 100), 'interpolation drift')
    need(len(iso) <= 4, 'interrupted isolated pairs')
    # Multiply net cost by 24000. z is 1000 times (u-1).
    for z in (0, 346):
        net = 24*(2000+z)*dd+12*(1000-z)*dg+24000*(len(g)+len(iso)-len(h))
        net += z*(post-cost)
        need(net <= 24000, ('response', name, h, query, net))
    return name


def fans():
    # All six orientations. Check the smart negative before testing a rigid cut.
    for word in ('ssss', 'Lsss', 'LLss', 'LsLs', 'LLLs', 'LLLL'):
        h = [7, 25]
        nxt = 32
        for v, letter in zip((2, 4, 8, 16), word):
            h.append(v | nxt)
            if letter == 'L':
                h.extend((7*nxt, 10*nxt, 20*nxt))
                nxt *= 16
            nxt *= 2
        h = tuple(sorted(h))
        j = word.count('L')
        charge, pairs = profile(h)
        need(charge == (4+j)*12+8*j+3 and not pairs, 'fan charge')
        after, new = profile(tuple(e for e in h if not e & 1))
        need(after-charge == 48-3 and len(new) == 4-j, 'fan cuts')
        neg, _ = profile(tuple(e & ~1 for e in h))
        need(neg <= charge, 'smart center')
        high_check(h, 1)
    # Two paths closing cycles, and two distinct triples making a parallel pair.
    for hs in [(7, 10, 12, 49, 80, 96), (7, 11), (3, 3),
               (3, 6, 12, 24, 48, 96, 192)]:
        h = tuple(sorted(hs))
        for query in range(1, 1 << max(hs).bit_length()):
            if not any(e & query == e for e in h):
                high_check(h, query)
    print('Six arm configurations, cycle and path stress cases verified')


def probes():
    nstates = moves = 0
    names = set()
    for n in range(1, 6):
        for h in systems(n, (2, 3), True):
            if profile(h)[1]:
                continue
            nstates += 1
            for test in range(1, 1 << n):
                if not any(test & e == e for e in h):
                    names.add(high_check(h, test))
                    moves += 1
    need(len(names) == 7, ('response coverage', sorted(names)))
    # The new pair could complete two opposite halves of D at once.
    need(high_check((7, 25, 34, 80), 4 | 8) == 'two shrinks', 'simultaneous case')
    print('Small states', nstates, 'admissible probes', moves)
    profile.cache_clear()


def trap():
    words = tuple(sum(1 << (j*3+v) for j, v in enumerate(t))
                  for t in product(range(3), repeat=3))
    hits = tuple(sum(1 << i for i, w in enumerate(words) if w & e)
                 for e in range(512))

    @lru_cache(1500)
    def choose(f, height):
        if pop(f) == 1:
            return f.bit_length()-1
        if pop(f) > 1 << height:
            return None
        for e in range(1, 512):
            a, b = f & ~hits[e], f & hits[e]
            if min(a, b) == 0 or max(pop(a), pop(b)) > 1 << (height-1):
                continue
            t = choose(a, height-1)
            if t is not None:
                u = choose(b, height-1)
                if u is not None:
                    return e, t, u
        return None

    def replay(tree, height):
        for i, w in enumerate(words):
            v, h = tree, height
            while isinstance(v, tuple):
                need(h > 0 and 0 < v[0] < 512, 'tree shape')
                v = v[2] if v[0] & w else v[1]
                h -= 1
            need(v == i, 'wrong support')

    tree = choose((1 << 27)-1, 5)
    need(tree is not None and len(words) > 16, 'trap')
    replay(tree, 5)
    reject('four tests', lambda: replay(tree, 4))
    reject('root exchange', lambda: replay((tree[0], tree[2], tree[1]), 5))
    reject('empty test', lambda: replay((0, tree[1], tree[2]), 5))
    choose.cache_clear()
    print('Three triples, exact depth five, all 27 leaves replayed, root mask', tree[0])


def main():
    audit()
    parameters()
    thresholds()
    entropy_tests()
    port_tests()
    prices()
    secondary_barrier()
    fans()
    layers()
    probes()
    trap()
    need(len(set(mutations)) == len(mutations) >= 10, 'mutation coverage')
    print('Semantic mutations rejected', len(mutations))
    print('PASS')


if __name__ == '__main__':
    main()
