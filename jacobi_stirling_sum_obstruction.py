"""Exact verification for Jacobi--Stirling identities and obstructions.

Requires Python 3 and SymPy. Run:
    python3 jacobi_stirling_sum_obstruction.py

The main counterexample is exact and disproves a proposed general
two-state closure principle. It is NOT a counterexample to the actual
Jacobi--Stirling sequence or to Gessel--Lin--Zeng Conjecture 15.

The checks also compare the x=1 factorial formula and its multiplier
factorization with the exact two-state recurrence for 1 <= N <= 8.
Their all-N proofs are in the accompanying manuscript. Additional
checks verify the q-product identities in stated finite ranges and
two exact obstructions to broader stability arguments. None of these
checks is an all-degree bivariate stability certificate.

Explicit checks remain active even when Python is invoked with -O.
"""

import sympy as sp
from sympy.functions.combinatorial.numbers import stirling

x, v, lam, alpha = sp.symbols("x v lam alpha")


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def equal(p, q, message):
    require(sp.expand(p - q) == 0, message)


def E(p, L):
    return sp.expand(
        (1 + L*x)*p + x*(1-x)*sp.diff(p, x) - x*v*sp.diff(p, v)
    )


def nonnegative(p):
    return all(c >= 0 for c in sp.Poly(p, x, v).coeffs())


def verify_obstruction():
    h = (1+x)*(1+2*x)*(1+3*x)
    R = sp.expand(h*(4+9*v+4*v**2))
    F = sp.expand(h*(4+2*v))
    require(nonnegative(F) and nonnegative(R-F), "Coefficient ordering")
    equal(R-F, h*v*(7+4*v), "Stable difference factorization")
    equal(R.subs(v, 0), F.subs(v, 0), "Common v=0 fiber")
    require(sp.Poly(R, x, v).total_degree() == 5, "Total degree of R")
    require(sp.Poly(F, x, v).total_degree() == 4, "Total degree of F")
    require(sp.degree(R, x) == sp.degree(F, x) == 3, "x degrees")
    require(sp.degree(R, v) == 2 and sp.degree(F, v) == 1, "v degrees")

    q = 4+(9+4*lam)*v+(4+2*lam)*v**2
    equal(R+lam*v*F, h*q, "Positive pencil factorization")
    disc_in = sp.discriminant(q, v)
    equal(disc_in, 17+40*lam+16*lam**2, "Input discriminant")
    # For every lam >= 0, q has positive coefficients and strictly
    # positive discriminant, so both its roots are strictly negative.
    require(all(c > 0 for c in sp.Poly(disc_in, lam).all_coeffs()),
            "Strict positivity of input discriminant for lam >= 0")

    Rnext = E(R+v*F, 8)
    Fnext = E(R, 8)
    require(nonnegative(Rnext) and nonnegative(Fnext), "Output coefficients")
    require(nonnegative(Rnext-Fnext), "Output coefficient ordering")
    equal(Rnext.subs(v, 0), Fnext.subs(v, 0), "Output common v=0 fiber")
    cubic = sp.expand((Rnext+v*Fnext).subs(x, 0))
    equal(cubic, 4+17*v+15*v**2+4*v**3, "Bad output fiber")
    disc_out = sp.discriminant(cubic, v)
    require(disc_out == -1055, "Negative cubic discriminant")
    require(sp.Poly(cubic, v).count_roots(-sp.oo, sp.oo) == 1,
            "Exactly one real root")
    print("Input positive pencil: discriminant = 17 + 40*lambda + 16*lambda**2")
    print("Output fiber: 4 + 17*v + 15*v**2 + 4*v**3")
    print("Output discriminant = -1055; one real and two nonreal roots")


def verify_product_identity(max_N=6):
    # R[d] and F follow the published exact two-state recurrence.
    diagonals = [sp.Integer(1)]
    R = F = sp.Integer(1)
    for d in range(1, max_N):
        R, F = E(R+v*F, 2*d), E(R, 2*d)
        diagonals.append(R)

    # q[m][N] is [t**N] product_{j=1}^m (1-j*t-j*j*v*t*t)^(-1).
    max_m = 2*max_N
    q = [[sp.Integer(0)]*(max_N+1) for _ in range(max_m+1)]
    for m in range(max_m+1):
        q[m][0] = sp.Integer(1)
        if m == 0:
            continue
        for N in range(1, max_N+1):
            q[m][N] = sp.expand(q[m-1][N] + m*q[m][N-1]
                              + (m*m*v*q[m][N-2] if N >= 2 else 0))

    comparisons = 0
    for N in range(1, max_N+1):
        numerator = sp.Poly(
            sp.expand(x*diagonals[N-1].subs(v, v*(1-x))), x, v
        )
        denominator_power = 2*N+1
        for m in range(max_m+1):
            coefficient = sp.Integer(0)
            for (a, b), c in numerator.terms():
                if m >= a:
                    coefficient += c*v**b*sp.binomial(
                        m-a+denominator_power-1, denominator_power-1
                    )
            equal(q[m][N], coefficient, f"Product/Eulerian identity N={N}, m={m}")
            comparisons += 1

    convolution_checks = 0
    for N in range(1, max_N+1):
        for m in range(5):
            convolution = sum(
                alpha**k*(1-alpha)**(N-k)
                * stirling(m+k, m, kind=2)
                * stirling(m+N-k, m, kind=2)
                for k in range(N+1)
            )
            equal(q[m][N].subs(v, alpha**2-alpha), convolution,
                  f"Ordinary-Stirling convolution N={N}, m={m}")
            convolution_checks += 1
    print(f"Product/Eulerian identity: {comparisons} exact checks, "
          f"1 <= N <= {max_N}, 0 <= m <= {max_m}")
    print(f"Ordinary-Stirling convolution: {convolution_checks} symbolic checks, "
          f"1 <= N <= {max_N}, 0 <= m <= 4")


def verify_x_one_formula(max_N=8):
    """Compare both closed forms with the full polynomial recurrence."""
    R = F = sp.Integer(1)
    for N in range(1, max_N+1):
        if N > 1:
            d = N-1
            R, F = E(R+v*F, 2*d), E(R, 2*d)
        factorial_formula = sum(
            sp.Rational(
                sp.factorial(2*N-r),
                2**(N-2*r)*3**r*sp.factorial(N-2*r)*sp.factorial(r)
            )*v**r
            for r in range(N//2+1)
        )
        matching = sum(
            sp.binomial(N-r, r)*(sp.Rational(4, 3)*v)**r
            for r in range(N//2+1)
        )
        operator_formula = matching
        for k in range(1, N+1):
            operator_formula = sp.expand(
                (N+k)*operator_formula-v*sp.diff(operator_formula, v)
            )
        operator_formula *= sp.Rational(1, 2**N)
        equal(R.subs(x, 1), factorial_formula,
              f"x=1 factorial formula N={N}")
        equal(operator_formula, factorial_formula,
              f"x=1 multiplier factorization N={N}")
    print(f"x=1 factorial formula and multiplier factorization: "
          f"{2*max_N} exact comparisons, 1 <= N <= {max_N}")


def verify_q_six_obstruction():
    """Prove the q_6(m;0) factorization by polynomial differences."""
    m = sp.symbols("m")
    quintic = 63*m**5+315*m**4+315*m**3-91*m**2-42*m+16
    q = [
        sp.Integer(1),
        m*(m+1)/2,
        m*(m+1)*(m+2)*(3*m+1)/24,
        m**2*(m+1)**2*(m+2)*(m+3)/48,
        m*(m+1)*(m+2)*(m+3)*(m+4)
        *(15*m**3+30*m**2+5*m-2)/5760,
        m**2*(m+1)**2*(m+2)*(m+3)*(m+4)*(m+5)
        *(3*m**2+7*m-2)/11520,
        sp.prod(m+j for j in range(7))*quintic/2903040,
    ]
    for N in range(1, 7):
        equal(q[N]-q[N].subs(m, m-1), m*q[N-1],
              f"All-m finite-difference identity N={N}")
        require(q[N].subs(m, 0) == 0, f"Zero initial value N={N}")
    require(sp.discriminant(quintic, m) == -671668614380510208,
            "Negative q_6 quintic discriminant")
    require(sp.Poly(quintic, m).count_roots(-sp.oo, sp.oo) == 3,
            "Three real roots of q_6 quintic")
    print("q_6(m;0) factorization: all-m finite-difference identities verified")
    print("q_6 quintic discriminant = -671668614380510208; "
          "three real and two nonreal roots")


def verify_termwise_pf_obstruction():
    """Check an exact Eulerian-transform counterexample, not the q product."""
    m = sp.symbols("m")
    T = (1+x)**2+v*(2+4*x+x**2)
    a = m*(m+1)*(m+2)*(m+3)*(2*m**2+6*m+7)/360
    b = m*(m+1)*(m+2)*(7*m**2+19*m+14)/120

    def binomial_polynomial(top, k):
        return sp.prod(top-j for j in range(k))/sp.factorial(k)

    equal(a, binomial_polynomial(m+5, 6)
          + 2*binomial_polynomial(m+4, 6)
          + binomial_polynomial(m+3, 6), "Binomial formula for a_m")
    equal(b, 2*binomial_polynomial(m+4, 5)
          + 4*binomial_polynomial(m+3, 5)
          + binomial_polynomial(m+2, 5), "Binomial formula for b_m")
    require(a.subs(m, 0) == b.subs(m, 0) == 0, "q_0 boundary")
    require(a.subs(m, 1) == 1 and b.subs(m, 1) == 2,
            "First matching-polynomial value")

    # Sum a polynomial in m against x**m exactly by powers of x*d/dx.
    power_sums = [1/(1-x)]
    for j in range(1, 7):
        power_sums.append(sp.cancel(x*sp.diff(power_sums[-1], x)))
    generating_function = sum(
        c*power_sums[j] for (j,), c in sp.Poly(a+v*b, m).terms()
    )
    target = x*T.subs(v, v*(1-x))/(1-x)**7
    require(sp.cancel(generating_function-target) == 0,
            "All-m Eulerian-transform identity")

    ratio = sp.cancel(a/b)
    slope = m*(14*m**3+104*m**2+265*m+217)/(
        3*(7*m**2+19*m+14)*(7*m**2+33*m+40)
    )
    require(sp.cancel(ratio.subs(m, m+1)-ratio-slope) == 0,
            "Strictly positive discrete root-ratio increment")
    require(ratio.subs(m, 1) == sp.Rational(1, 2), "Initial root ratio")
    # The displayed increment has positive numerator and denominator
    # for every m >= 1. Thus a_m/b_m >= 1/2 and the roots move left.
    scaled_fiber = sp.expand(10*T.subs(v, -sp.Rational(1, 10)))
    equal(scaled_fiber, 8+16*x+9*x**2, "Nonreal transformed fiber")
    require(sp.discriminant(scaled_fiber, x) == -32,
            "Negative transformed-fiber discriminant")
    print("Termwise PF/circle obstruction: exact Eulerian identity and "
          "all-m ratio increment verified")
    print("Transformed fiber, multiplied by 10: 8 + 16*x + 9*x**2; "
          "discriminant = -32")


if __name__ == "__main__":
    verify_obstruction()
    verify_product_identity()
    verify_x_one_formula()
    verify_q_six_obstruction()
    verify_termwise_pf_obstruction()
    print("All exact checks passed. No all-degree bivariate stability claim is made.")
