"""Exact certificates for the fixed-degree Jacobi--Stirling diagonal.
Requires Python 3 and SymPy.  No floating-point root or sign tests.
Usage: python jacobi_stirling_degree_diagonal.py [max_degree=15] [min_degree=1]
The analytic orientation argument in the research note turns the positive
x-discriminant certificates into mixed real stability.
"""
from math import comb, factorial
from sys import argv
import sympy as sp

x, u = sp.symbols('x u')


def T(s, p):
    """T_s p=(1+(s+deg p)x)p+x(1-x)p'. Coefficients ascending."""
    L = s + len(p) - 1
    r = [0] * (len(p) + 1)
    for j, c in enumerate(p):
        r[j] += (j+1)*c
        r[j+1] += (L-j)*c
    return r


def add(p, q):
    r = [0] * max(len(p), len(q))
    for j, c in enumerate(p): r[j] += c
    for j, c in enumerate(q): r[j] += c
    return r


def diagonal_step(F, G):
    H = {n: add(F.get(n, []), G.get(n, [])) for n in F.keys() | G.keys()}
    return ({n+1: T(n+1, p) for n, p in H.items()},
            {n: T(n, p) for n, p in F.items()})


def bernstein_scaled(p, a, b):
    """Degree-D Bernstein coefficients of p(a+(b-a)t), times D!."""
    c = list(map(int, p.shift(a).all_coeffs()[::-1]))
    D = len(c)-1
    c = [v*(b-a)**j*factorial(j)*factorial(D-j) for j,v in enumerate(c)]
    return [sum(comb(i,j)*c[j] for j in range(i+1)) for i in range(D+1)]


def positive_bernstein(B, depth=0):
    """Certify positivity on [0,1] by exact dyadic subdivision."""
    if min(B)>0:
        return (1, depth)
    assert B[0]>0 and B[-1]>0 and depth<24
    D=len(B)-1; v=B[:]
    left=[v[0]<<D]; right=[v[-1]<<D]
    for j in range(1,D+1):
        v=[a+b for a,b in zip(v,v[1:])]
        left.append(v[0]<<(D-j));right.append(v[-1]<<(D-j))
    a,b=positive_bernstein(left,depth+1),positive_bernstein(right[::-1],depth+1)
    return a[0]+b[0],max(a[1],b[1])


def laguerre(p, r):
    f=g=h=0
    for c in reversed(p):
        h=h*r+2*g;g=g*r+f;f=f*r+c
    return g*g-f*h


def run(max_d=15, min_d=1):
    F,G={1:[1]},{}
    P=[sp.Integer(1),u]
    for d in range(1,max_d+1):
        F,G=diagonal_step(F,G)
        H={n:add(F.get(n,[]),G.get(n,[])) for n in F.keys()|G.keys()}
        N=d+1; m=(N+1)//2
        assert set(H)==set(range(m,N+1))
        assert all(len(p)==d+1 for p in H.values())
        P.append(sp.expand(u*(P[-1]+P[-2])))
        p=sp.expand(sum(a[0]*u**n for n,a in H.items()))
        q=sp.expand(sum(a[1]*u**n for n,a in H.items()))
        assert p==P[N]
        # Verify the explicit formula for the x-derivative at the nonzero
        # roots of P_N, after clearing denominators.
        expr=(2*u+9)*(4+u)*q-u*P[N-1]*((2**(N+2)-2)*(4+u)-(N+1)*(2*u+9))
        assert sp.rem(expr,sp.cancel(p/u**m),u)==0
        if d==11:
            mix=[350*a+b for a,b in zip(H[6],H[12])]
            assert laguerre(mix,-10)==-119559485505979743930081710710089956
            print('d=11 arbitrary positive mixture: exact Laguerre violation',flush=True)
        if d<min_d:continue
        h=sum(sum(c*x**j for j,c in enumerate(p))*u**(n-m) for n,p in H.items())
        disc=sp.Poly(sp.discriminant(h,x),u)
        # Positive for u>=0 by monomial coefficients, and for u<=-4
        # by the coefficients of disc(-4-v), v>=0.
        assert all(c>0 for c in disc.all_coeffs())
        assert all(int(c)*(-1)**j>0 for j,c in enumerate(disc.shift(-4).all_coeffs()[::-1]))
        # The compact interval [-4,0] is covered exactly.
        leaves,depth=positive_bernstein(bernstein_scaled(disc,-4,0))
        print(f'd={d}: deg discriminant={disc.degree()}, leaves={leaves}, depth={depth}',flush=True)


if __name__=='__main__':
    run(int(argv[1]) if len(argv)>1 else 15, int(argv[2]) if len(argv)>2 else 1)
