#!/usr/bin/env python3
"""Exact checks for the shifted states and the x=1 first derivative identity.

Requires Python 3 and SymPy. Run:
    python3 jacobi_stirling_shift_tangent.py

All checks use exact rational or integer arithmetic and explicit exceptions.
The finite checks support reproducibility; the unrestricted-degree statements
are proved in the accompanying manuscript. This program does not claim global
bivariate stability of R_d in every degree.
"""

from __future__ import annotations

import sympy as sp


x, v, z = sp.symbols("x v z")


def require(condition: object, message: str) -> None:
    """Raise on a failed check, including when Python runs with -O."""
    if not bool(condition):
        raise RuntimeError(message)


def same(left: sp.Expr, right: sp.Expr, message: str) -> None:
    require(sp.expand(left - right) == 0, message)


def D(parameter: int, polynomial: sp.Expr) -> sp.Expr:
    return sp.expand(
        (1 + parameter * x) * polynomial
        + x * (1 - x) * sp.diff(polynomial, x)
    )


def E(parameter: int, polynomial: sp.Expr) -> sp.Expr:
    return sp.expand(
        (1 + parameter * x) * polynomial
        + x * (1 - x) * sp.diff(polynomial, x)
        - x * v * sp.diff(polynomial, v)
    )


def K(parameter: int, polynomial: sp.Expr) -> sp.Expr:
    return sp.expand(
        (1 + parameter * x) * polynomial
        + x * (1 - x) * sp.diff(polynomial, x)
        + x * (1 - z) * sp.diff(polynomial, z)
    )


def mean(n: sp.Expr | int, i: sp.Expr | int) -> sp.Expr:
    n, i = sp.sympify(n), sp.sympify(i)
    return (12 * n - 5 * i - 7) / 10 - i * (i - 1) / (15 * (3 * n - i))


def count(n: int, i: int) -> sp.Expr:
    return sp.factorial(3 * n - i) / (
        sp.Integer(2) ** i
        * sp.Integer(3) ** (n - i)
        * sp.factorial(i)
        * sp.factorial(n - i)
    )


def rho_formula(N: int) -> sp.Expr:
    return sp.expand(
        sum(
            sp.factorial(2 * N - r)
            * v**r
            / (
                sp.Integer(2) ** (N - 2 * r)
                * sp.Integer(3) ** r
                * sp.factorial(N - 2 * r)
                * sp.factorial(r)
            )
            for r in range(N // 2 + 1)
        )
    )


def check_symbolic_identities() -> None:
    n, i, N, r = sp.symbols("n i N r")
    a = 3 * n - i + 1
    ratio_zero = 3 * (n + 1 - i) / (a * (a + 1) * (a + 2))
    ratio_one = 2 * i / ((a + 1) * (a + 2))
    require(
        sp.factor((a + 1) * (a * ratio_zero + ratio_one) - 1) == 0,
        "The symbolic counting recurrence failed.",
    )
    induced_mean = a * (
        (2 * a - 1) * ratio_zero
        + (a - 1) * mean(n, i) * ratio_zero
        + (1 + mean(n, i - 1)) * ratio_one
    )
    require(
        sp.factor(induced_mean - mean(n + 1, i)) == 0,
        "The symbolic mean induction failed.",
    )
    require(mean(1, 0) == sp.Rational(1, 2), "The first mean base case failed.")
    require(mean(1, 1) == 0, "The second mean base case failed.")

    # This is (r+1)c_(r+1)/c_r for the factorial coefficients of rho_N.
    adjacent_ratio = 4 * (N - 2 * r) * (N - 2 * r - 1) / (3 * (2 * N - r))
    tangent_mean = 7 * (N - 1) / sp.Integer(10) - r / sp.Integer(5) - adjacent_ratio / 20
    require(
        sp.factor(mean(N - r, N - 2 * r) - tangent_mean) == 0,
        "The symbolic first-derivative coefficient identity failed.",
    )
    print("Symbolic counting recurrence, mean induction, and tangent coefficient identity: exact residuals are zero")


def check_integer_states(max_d: int = 8) -> list[sp.Expr]:
    R = [sp.Integer(1)]
    F = [sp.Integer(1)]
    U = [sp.Integer(1)]
    V = [sp.Integer(1)]
    for d in range(1, max_d + 1):
        R.append(E(2 * d, R[d - 1] + v * F[d - 1]))
        F.append(E(2 * d, R[d - 1]))
        U.append(K(2 * d, U[d - 1] + z * V[d - 1]))
        V.append(K(2 * d, U[d - 1] + V[d - 1]))

    for d in range(max_d + 1):
        substitution = {v: (z - 1) / sp.Integer(4)}
        same(
            U[d],
            2**d * (2 * R[d] - F[d]).subs(substitution),
            f"The defining identity for U_{d} failed.",
        )
        same(
            V[d],
            2**d * F[d].subs(substitution),
            f"The defining identity for V_{d} failed.",
        )
        for label, polynomial in (("U", U[d]), ("V", V[d])):
            poly = sp.Poly(polynomial, x, z, domain=sp.QQ)
            require(
                all(coefficient.q == 1 and coefficient >= 0 for coefficient in poly.coeffs()),
                f"{label}_{d} has a coefficient that is not a nonnegative integer.",
            )
            require(poly.total_degree() <= 2 * d, f"The total-degree bound for {label}_{d} failed.")
        require(U[d].subs({x: 0, z: 0}) == 1, f"The constant of U_{d} failed.")
        require(V[d].subs({x: 0, z: 0}) == d + 1, f"The constant of V_{d} failed.")

        shifted_R = sp.Poly(sp.expand(R[d].subs(v, z - sp.Rational(1, 4))), x, z, domain=sp.QQ)
        require(
            all(coefficient >= 0 for coefficient in shifted_R.coeffs()),
            f"R_{d}(x,z-1/4) has a negative coefficient.",
        )
        require(
            shifted_R.coeff_monomial(1) == sp.Rational(d + 2, 2 ** (d + 1)),
            f"The shifted constant of R_{d} failed.",
        )

    print(f"Integer state recurrence: {2 * (max_d + 1)} exact defining comparisons, 0 <= d <= {max_d}")
    print("U,V coefficients are nonnegative integers; total degree <= 2d; constants are 1 and d+1")
    print("Shifted R coefficients are nonnegative; constant is (d+2)/2**(d+1)")
    return R


def check_direct_insertions(R: list[sp.Expr], max_n: int = 8) -> None:
    rows: dict[int, dict[int, sp.Expr]] = {1: {0: 1 + x, 1: sp.Integer(1)}}
    for n in range(1, max_n):
        current = rows[n]
        rows[n + 1] = {}
        for i in range(n + 2):
            a = 3 * n - i + 1
            rows[n + 1][i] = D(a, D(a - 1, current.get(i, sp.Integer(0))) + current.get(i - 1, sp.Integer(0)))

    pair_count = 0
    for n in range(1, max_n + 1):
        for i in range(n + 1):
            polynomial = rows[n][i]
            require(polynomial.subs(x, 1) == count(n, i), f"The count formula failed at n={n}, i={i}.")
            require(
                sp.diff(polynomial, x).subs(x, 1) == count(n, i) * mean(n, i),
                f"The mean formula failed at n={n}, i={i}.",
            )
            pair_count += 1
    print(f"Direct insertion polynomials: {pair_count} exact counting and mean identities, 1 <= n <= {max_n}")

    for N in range(1, max_n + 1):
        diagonal = sum(rows[N - r][N - 2 * r] * v**r for r in range(N // 2 + 1))
        same(diagonal, R[N - 1], f"The original diagonal and two-state recurrence disagree at N={N}.")
    print(f"Original diagonals and two-state R recurrence: {max_n} exact comparisons")


def check_tangent(R: list[sp.Expr], max_N: int = 8) -> None:
    for N in range(1, max_N + 1):
        rho = rho_formula(N)
        same(R[N - 1].subs(x, 1), rho, f"The factorial formula for rho_{N} failed.")
        expected = (
            sp.Rational(7 * (N - 1), 10) * rho
            - sp.Rational(1, 20) * (1 + 4 * v) * sp.diff(rho, v)
        )
        same(
            sp.diff(R[N - 1], x).subs(x, 1),
            expected,
            f"The first-derivative identity failed at N={N}.",
        )
    print(f"Factorial specialization and x=1 first derivative: {2 * max_N} exact comparisons, 1 <= N <= {max_N}")


def main() -> None:
    check_symbolic_identities()
    R = check_integer_states(8)
    check_direct_insertions(R, 8)
    check_tangent(R, 8)
    print("All exact checks passed. No global all-degree bivariate stability claim is made.")


if __name__ == "__main__":
    main()
