"""Exact Ooms log-concavity certificate for b=h*r+1 or h*r-1.

Both residues a=+r or -r modulo b and both parameter orders are checked.
Run with Python 3 and SymPy. The expansions use only integer coefficients
and cover unbounded parameters. See the manuscript for the reduction.
"""
from collections import defaultdict
from itertools import product
from sympy import ZZ
from sympy.polys.rings import ring
R, a, b, c, d, v = ring('a,b,c,d,v', ZZ)
gens = (a, b, c, d, v)
zero = (0,) * len(gens)
unit = {x: next(iter(x)) for x in gens}

def parts(p):
    p = R(p)
    return (p.get(zero, 0), [(x, p.get(unit[x], 0)) for x in gens if p.get(unit[x], 0)])

def substitute(xs, x, y):
    return tuple((R(p).compose(x, y) for p in xs))

def feasible(xs, width, variables):
    """Parameterize the points at which an affine interval is nonempty."""
    k, l = parts(width)
    assert all((w > 0 and x in variables for x, w in l)), (xs, width, l)
    if k >= 0:
        yield (xs, width)
        return
    if not l:
        return
    x, w = l[0]
    s = (-k + w - 1) // w
    yield from feasible(substitute(xs, x, x + s), R(width).compose(x, x + s), variables)
    for j in range(s):
        yield from feasible(substitute(xs, x, j), R(width).compose(x, j), variables)

def fill(xs, lo, hi, fresh):
    """Cover an affine interval by nonnegative-parameter substitutions."""
    lo = R(lo)
    width = hi - lo
    for vals, L in feasible((*xs, lo), width, tuple((x for x in gens if x != fresh))):
        k, l = parts(L)
        for j in range(k + 1):
            yield (*vals[:-1], vals[-1] + j)
        pref = R(k)
        for x, w in l:
            for j in range(w):
                sub = x + fresh + int(j > 0)
                yield (*substitute(vals[:-1], x, sub), vals[-1].compose(x, sub) + pref + w * fresh + j)
            pref += w * x

def parity(xs, n):
    _, lin = parts(n)
    out = [xs]
    for x, w in lin:
        if w % 2:
            out = [substitute(val, x, 2 * x + j) for val in out for j in (0, 1)]
    return out

def cmp(p, q=0):
    k, l = parts(p - q)
    values = [k, *[v for _, v in l]]
    if all((t >= 0 for t in values)):
        return int(any((t > 0 for t in values)))
    if all((t <= 0 for t in values)):
        return -1
    raise ValueError(('mixed signs', p, q, p - q))

def mul(P, Q):
    val = defaultdict(int)
    for i, c in P.items():
        for j, d in Q.items():
            val[i + j] += c * d
    return {i: c for i, c in val.items() if c}

def add(P, Q):
    val = defaultdict(int, P)
    for i, c in Q.items():
        val[i] += c
    return {i: c for i, c in val.items() if c}

def X(n, c=1):
    return {n: c, n + 1: -c, n + 2: c}

def terms(m, M, sign, small, reverse):
    """Return the full low-degree numerator for the exterior cumulative sequence."""
    ell = m + M - (sign < 0)
    r, h = (m, M) if small else (M, m)
    if not reverse and sign == 1:
        C = add(X(0), add({m + 1: -1}, add({M + 1: -1}, {ell + 1: 1})))
        G = add(X(0), add(X(r, -1), add({h + 1: -1}, X(ell))))
    elif not reverse:
        C = add({0: 1, m: -1, ell + 1: 1}, X(M - 1, -1))
        if small:
            C = add(C, add({M - 1: 1, M: -2, M + 1: 1}, {m - 1: -1, m: 2, m + 1: -1}))
        G = add(X(0), add(X(m, -1), add(X(M, -1), {ell + 2: 1})))
    elif sign == 1:
        C = add({0: 1, M: -1}, {m: -1})
        C = add(C, X(ell - 1))
        G = add(add(X(0), X(h, -1)), add({r + 1: -1}, X(ell)))
    else:
        C = add({0: 1, M: -1, ell + 1: 1}, X(m - 1, -1))
        if small:
            C = add(C, add({m - 1: 1, m: -2, m + 1: 1}, {M - 1: -1, M: 2, M + 1: -1}))
        G = add({0: 1}, add(X(ell), add(X(M - 1, -1), X(m - 1, -1))))
    terms = []
    for i, coef in mul(C, G).items():
        if cmp(i, ell) <= 0:
            terms.append((i, coef))
        elif R(i - ell).get(zero, 0) <= 0:
            raise ValueError('A truncation threshold meets the last index.')
    return terms

def slices(m, M, sign, small, reverse):
    ell = m + M - (sign < 0)
    tt = terms(m, M, sign, small, reverse)
    points = {R(1), R(ell)}
    points.update((R(i - 1) for i, _ in tt))
    points.update((R(x) for x in (m - 1, m, 2 * m - 4, 2 * m - 3, 2 * m - 2, 2 * m - 1, 2 * m, 2 * m + 1)))
    from functools import cmp_to_key
    pts = sorted((p for p in points if cmp(p, 1) >= 0 and cmp(p, ell) <= 0), key=cmp_to_key(cmp))
    for lo, Ahi in zip(pts, pts[1:]):
        if not parts(Ahi - lo - 1)[1] and parts(Ahi - lo - 1)[0] < 0:
            continue
        active = [(i, j) for i, j in tt if cmp(lo, i - 1) >= 0]
        state = tuple((cmp(lo, x) >= 0 for x in (m - 1, m, 2 * m - 4, 2 * m - 3, 2 * m - 2, 2 * m - 1, 2 * m, 2 * m + 1)))
        yield (lo, Ahi - 1, active, state)

def cohorts(K=8):
    for mode in (0, 1):
        for a0, b0 in product(range(K + 1), repeat=2):
            a1 = a + K if a0 == K else a0
            b1 = b + K if b0 == K else b0
            if mode == 0:
                m = a1 + b1
                M = m + a1
            else:
                m = a1 + 2
                M = 2 * m + 1 + b1
            for (mm, MM), _ in feasible((m, M), R(m) - 2, (a, b)):
                yield (mm, MM)

def B(x):
    return (x + 1) * (x + 2) * (x + 3) * (x + 4)

def slack(vals):
    return vals[1] ** 2 - vals[0] * vals[2]

def outer(n, term_pairs):
    return [sum((coef * B(n + i - w) for w, coef in term_pairs)) for i in (-1, 0, 1)]

def split_n(m, M, sign, small, reverse):
    for lo, hi, acts, state in slices(m, M, sign, small, reverse):
        vals = (m, M, *[p for p, c in acts])
        for m1, M1, *rest in fill(vals, lo, hi, c):
            *active, n = rest
            yield (m1, M1, n, tuple(zip(active, [co for p, co in acts])), state)

def split_j(m, M, n, active, state, sign):
    s0, s1, s2, s3, s4, s5, s6, s7 = state
    for vals in parity((m, M, n, *[i for i, k in active]), n):
        m1, M1, n1, *_ = vals
        f = R((n1 - n1.get(zero, 0) % 2) / 2)
        top = n1 if not s0 else m1 - (1 if sign == 1 else 2)
        all_below_half = s4 if sign == 1 else s2
        views = [(1, top if all_below_half else f, 0)]
        if not all_below_half:
            if sign == 1:
                views.append((f + 1, f + 1, 1))
                views.append((f + 2, top, 3))
            else:
                views.append((f + 1, top, 3))
        for lo, hi, refl in views:
            pool = [(vals, hi)]
            if refl == 1:
                pool = []
                for yy, _ in feasible((*vals, lo), top - lo, gens[:-1]):
                    pool.append((yy[:-1], yy[-1]))
            for data, upper in pool:
                lower = upper if refl == 1 else lo
                for m2, M2, n2, *OTHER in fill(data, lower, upper, v):
                    *acts, j = OTHER
                    yield (m2, M2, n2, j, tuple(zip(acts, [k for i, k in active])), refl, 0)
    if sign == 1 and s1:
        yield (m, M, n, m, active, 0 if s6 else 1 if s4 else 3, 1 + int(M == m))
    if sign == -1 and s0:
        mm, lin = parts(M - m)
        assert not lin or mm > 0
        yield (m, M, n, m - 1, active, 0 if s4 else 3, 1 + int(M == m))

def boundary(m, M, n, j, active, refl, cap, sign, reverse):
    e = outer(n, active)
    out = []
    for i, y in zip((-1, 0, 1), e):
        k = j + i
        if sign == -1:
            correction = -(k * (k + 1) * (k + 2) * (k + 3) + (k - 1) * k * (k + 1) * (k + 2))
            if refl:
                u = 2 * j - n - 1 + i
                correction += B(u - 1) - B(u - 2) + B(u - 3) if reverse else u * (u + 1) * (u + 2) * (u + 3)
            if i == 1:
                correction += 24 * cap
        else:
            correction = -2 * (k ** 4 + 11 * k * k)
            if refl:
                u = 2 * j - n - 1 + i
                if not reverse:
                    correction += u * (u + 1) * (u * u + u + 10)
                elif refl == 3 or (refl == 1 and i >= 0 and (u != 0)):
                    correction += 24 + 24 * (u - 1) * u + (u + 1) * u * (u - 1) * (u - 2)
            if i == 1:
                correction += 24 * cap
        out.append(y + correction)
    return out

def verify():
    counts = [0, 0, 0]
    bad = []
    for m, M in cohorts():
        for sign, small, reverse in product((-1, 1), (False, True), (False, True)):
            for case in split_n(m, M, sign, small, reverse):
                P = slack(outer(case[2], case[3]))
                counts[0] += 1
                counts[2] += len(P)
                if min(P.values(), default=0) < 0:
                    bad.append(('outer', case, sign, small, reverse, P))
                for dat in split_j(*case, sign):
                    P = slack(boundary(*dat, sign, reverse))
                    if min(P.values(), default=0) < 0:
                        bad.append(('boundary', dat, sign, small, reverse, P))
                    counts[1] += 1
                    counts[2] += len(P)
    return (counts, bad)

def small_cases():

    def coeff(vec, i):
        return vec[i] if 0 <= i < len(vec) else 0

    def convolve(left, right):
        out = [0] * (len(left) + len(right) - 1)
        for i, a in enumerate(left):
            for j, b in enumerate(right):
                out[i + j] += a * b
        return out

    def coefficients(r, h, sign):
        if sign == 1:
            C = convolve([1] * r, [1] * h)
            return [1] + C
        C = [0] + convolve([1] * r, [1] * (h - 1))
        for i in range(r - 1):
            C[i] += 1
        return C

    def arrays(r, h, sign):
        C = coefficients(r, h, sign)
        ell = len(C)
        F = [coeff(C, i) - coeff(C, i - 1) for i in range(ell + 1)]
        V = convolve(C, C[::-1])
        K = convolve(F, F[::-1])
        J = [coeff(F, i) - coeff(F, i - r) for i in range(ell + r + 1)]
        return (ell, V, K, J)
    for r, h in ((2, 2), (2, 3), (3, 2), (3, 3)):
        ell, V, K, J = arrays(r, h, -1)
        for i in range(1, ell):
            if coeff(V, i - 1) - coeff(V, i - 2) + J[i] < 0:
                raise ValueError(('exterior small seed', r, h, i))
    for r, h in ((2, 3), (3, 2), (3, 3)):
        ell, V, K, J = arrays(r, h, -1)

        def window(u):
            return sum((coeff(K, ell + i) for i in range(u - 1, u + 3)))
        for u in range(2, ell + 4):
            if window(u) - window(0) + coeff(J, ell - u - 2) - coeff(J, ell - u + 2) > 0:
                raise ValueError(('central small seed', r, h, u))
if __name__ == '__main__':
    small_cases()
    c, errors = verify()
    if errors:
        raise ValueError(('negative polynomial coefficient', errors[0]))
    print(f'Verified {c[0]} exterior and {c[1]} boundary polynomials, with {c[2]} nonzero coefficients.')
