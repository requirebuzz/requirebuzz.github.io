#!/usr/bin/env python3
"""Exact finite tests for the deformed-centre leading reduced norm.

Python 3.10+, standard library only. Run with python3 Iwasawa-wild-check.py.
No data files, network, or previous scripts. These tests do not prove SK_1
vanishing or verify descent, localization, arithmetic, or priority.

Two cyclic degree-four examples in Q_2(z), z a primitive 16th root:
  K=Q_2(i), L=Q_2(z),  i=z^4,  P=1-z,       sigma(z)=z^5,
  K=Q_2,    L=Q_2(z+z^-1),     P=z+z^-1,    sigma(z)=z^3 (restricted).
The letter P denotes an actual uniformizer here. The central parameter W
satisfies W^t=pi^a (1+T), with pi=1-i or 2. The crossed generator u has
u^4=W and u x=sigma(x) u. We keep W formal throughout.

The determinant of 1+sum_j c_j P^ell_j u^j is evaluated as a polynomial
in W, by an independent subset expansion of its 4 by 4 splitting matrix.
Negative ell are allowed. We clear all denominators by a single power of 2.
The exact coefficient weight at W^k is v_K(coeff)+ak/t. Different exponents
with the same weight differ by multiples of t and give distinct powers of
the transcendental residue 1+T. Thus comparisons of leading supports lose
no polynomial cancellations. Both residue fields are F_2, so every nonzero
graded scalar in a fixed K-degree is 1 in the uniformizer basis.
"""
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache


def require(condition, *data):
    if not condition:
        raise AssertionError(data)


# Z[z] = Z[X]/(X^8+1). All denominators are tracked separately.
ZERO = (0,) * 8
ONE = (1,) + (0,) * 7


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def scale(x, c):
    return tuple(c * a for a in x)


def mul(x, y):
    out = [0] * 15
    for i, a in enumerate(x):
        if a:
            for j, b in enumerate(y):
                out[i + j] += a * b
    for i in range(8, 15):
        out[i - 8] -= out[i]
    return tuple(out[:8])


def power(x, m):
    require(m >= 0)
    y = ONE
    while m:
        if m & 1:
            y = mul(y, x)
        m >>= 1
        if m:
            x = mul(x, x)
    return y


def conjugate(x, k):
    z = [0] * 8
    for i, c in enumerate(x):
        q, r = divmod(i * k, 8)
        z[r] += (-1 if q % 2 else 1) * c
    return tuple(z)


def v2(m):
    require(m != 0)
    return (m & -m).bit_length() - 1


def cyclotomic_val(x):
    """v_(1-z) via z=1-(1-z); degrees 0,...,7 are distinct mod 8."""
    from math import comb
    coeff = [sum(comb(i, j) * x[i] for i in range(j, 8)) for j in range(8)]
    return min(8 * v2(c) + j for j, c in enumerate(coeff) if c)


@dataclass(frozen=True)
class Case:
    name: str
    P: tuple
    twice_inverse: tuple
    sigma: int
    abs_e_K: int
    breaks: tuple

    def val_K(self, x):
        require(x != ZERO)
        a, b = x[0], x[4]
        require(all(c == 0 for i, c in enumerate(x) if i not in (0, 4)), x)
        if self.abs_e_K == 1:
            require(b == 0, x)
            return v2(a)
        return v2(a * a + b * b)  # v_2 of the Gaussian norm

    def val_L(self, x):
        v = cyclotomic_val(x)
        q = 8 // (4 * self.abs_e_K)
        require(v % q == 0)
        return v // q

    def check_constants(self):
        require(mul(self.P, self.twice_inverse) == scale(ONE, 2))
        require(self.val_L(self.P) == 1)
        require(conjugate(self.P, self.sigma**4) == self.P)
        for h in (1, 2):
            s = self.sigma ** (2 ** (h - 1))
            diff = add(conjugate(self.P, s), scale(self.P, -1))
            require(self.val_L(diff) - 1 == self.breaks[h])

    @lru_cache(None)
    def numerator(self, ell, row):
        x = power(self.P if ell >= 0 else self.twice_inverse, abs(ell))
        return conjugate(x, self.sigma**row)


PI1 = (1, -1, 0, 0, 0, 0, 0, 0)
PI2 = (0, 1, 0, 0, 0, 0, 0, -1)
CASES = (
    Case("cyclotomic", PI1, (1,) * 8, 5, 2, (0, 3, 7)),
    Case("real", PI2, add(scale(PI2, 4), scale(power(PI2, 3), -1)),
         3, 1, (0, 2, 4)),
)


def determinant_minus_one(case, terms):
    """terms=(j, numerator in Z[z], log2 denominator). Return (poly, D)
    where poly is 2^D times (Nrd(1+B)-1). No ramification formula used.
    """
    d = max((r for _, _, r in terms), default=0)
    identity = scale(ONE, 1 << d)
    states = {0: {0: ONE}}
    for row in range(4):
        matrix_row = [{} for _ in range(4)]
        matrix_row[row][0] = identity
        for j, x, r in terms:
            k, col = divmod(row + j, 4)
            v = scale(conjugate(x, case.sigma**row), 1 << (d - r))
            pol = matrix_row[col]
            pol[k] = add(pol.get(k, ZERO), v)
        nxt = {}
        for mask, pol in states.items():
            for col, entry in enumerate(matrix_row):
                if not entry or mask & (1 << col):
                    continue
                neg = (mask >> (col + 1)).bit_count() % 2
                dest = nxt.setdefault(mask | (1 << col), {})
                for j, x in pol.items():
                    for k, y in entry.items():
                        term = mul(x, y)
                        if neg:
                            term = scale(term, -1)
                        dest[j + k] = add(dest.get(j + k, ZERO), term)
        states = nxt
    poly = states[15]
    poly[0] = add(poly.get(0, ZERO), scale(ONE, -(1 << (4 * d))))
    return {j: c for j, c in poly.items() if c != ZERO}, 4 * d


def exact_weights(case, t, a, terms):
    inp = [(j, scale(case.numerator(ell, 0), c), max(-ell, 0))
           for j, ell, c in terms]
    poly, d = determinant_minus_one(case, inp)
    return {j: case.val_K(c) - d * case.abs_e_K + F(a * j, t)
            for j, c in poly.items()}


def predicted(case, t, a, n, terms):
    # d_i is the different exponent of the intermediate degree 2^i.
    b = case.breaks
    d = (0, b[1] + 1, 2 * (b[1] + 1) + b[2] + 1)
    lines = [(n + d[i] + 1) / (1 << i) - 1 for i in range(3)]
    H = min(lines)
    indices = [i for i in range(3) if lines[i] == H]
    active, support, multiplicities = set(), set(), Counter()
    for i in indices:
        q = 1 << i
        for j, ell, c in terms:
            require(c % 2 == 1)
            if ell + F(a * j, t) == n and j % q == 0 and (ell - b[i]) % q == 0:
                active.add(j)
                k = j // q
                multiplicities[k] += 1
                support.symmetric_difference_update({k})
    return H, indices, support, active, any(m > 1 for m in multiplicities.values())


def check_formula(case, t, a, n, terms, stats):
    require(min(ell + F(a * j, t) for j, ell, _ in terms) == n)
    H, indices, support, active, cancel = predicted(case, t, a, n, terms)
    require((len(indices) == 2) == (n in case.breaks[1:]))
    weights = exact_weights(case, t, a, terms)
    require(all(v >= H for v in weights.values()), case.name, t, a, n, H, weights)
    observed = {j for j, v in weights.items() if v == H}
    require(support == observed, case.name, t, a, n, H, support, observed, terms)
    stats["examples"] += 1
    stats["fractional_depth"] += n.denominator > 1
    stats["negative_power"] += any(ell < 0 for _, ell, _ in terms)
    stats["critical"] += len(indices) == 2
    stats["cancellation_at_one_or_more_exponents"] += cancel
    stats["nonzero_leading_form"] += bool(support)
    stats["nonintegral_H_times_t"] += (H * t).denominator > 1
    if active and len(active) < len(terms):
        kept = [x for x in terms if x[0] in active]
        projected = exact_weights(case, t, a, kept)
        require(all(v >= H for v in projected.values()))
        require({j for j, v in projected.items() if v == H} == observed)
        stats["additional_truncated_determinants"] += 1


def critical_commutators(case, t, a, stats):
    # Exact constant commutators [u,V] = (P/sigma^q P)^a,
    # or [V,P] = sigma^q P / P when t=1 and a is even.
    for h in (1, 2):
        q = 1 << (h - 1)
        s = case.sigma**q
        if a % 2:
            numerator = power(mul(case.P, conjugate(case.twice_inverse, s)), a)
            den = a
        else:
            require(t == 1)
            numerator = mul(conjugate(case.P, s), case.twice_inverse)
            den = 1
        diff = add(numerator, scale(ONE, -(1 << den)))
        require(case.val_L(diff) - 4 * case.abs_e_K * den == case.breaks[h])
        poly, _ = determinant_minus_one(case, [(0, diff, den)])
        require(not poly)
        stats["separate_critical_commutators"] += 1


def main():
    total = Counter()
    for case in CASES:
        case.check_constants()
        stats = Counter()
        # t=1 includes even a. Other t include shifts by negative P-powers.
        for t, choices in ((1, (1, 2, 3, 4)), (2, (1, 3, 5)), (4, (1, 3, 5))):
            for a in choices:
                critical_commutators(case, t, a, stats)
                for m in range(1, t * (case.breaks[2] + 4) + 1):
                    n = F(m, t)
                    # Dense: all 4t exponents at their least admissible depth.
                    terms = [(j, -((a * j - m) // t), (1, -1, 3, -5, 7)[(m+j) % 5])
                             for j in range(4 * t)]
                    check_formula(case, t, a, n, terms, stats)
                    if n in case.breaks[1:]:
                        # Keep one of the four initial monomials at a time.
                        for keep in range(4):
                            thin = [(j, ell + int(j % t == 0 and j != t * keep), c)
                                    for j, ell, c in terms]
                            check_formula(case, t, a, n, thin, stats)
        print(case.name, dict(stats))
        total.update(stats)
    print("PASS", dict(total))


if __name__ == "__main__":
    main()
