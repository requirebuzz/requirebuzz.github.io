#!/usr/bin/env python3
"""Finite checks of the differential construction in the mixed block with Z.

Run with Python 3.10+, standard library only. No input files or network.
Notation: a=p^r, e=p^s, q=p^k, N=e*q, j=N/p, M=p^(r+s-1),
zeta primitive of order p*M, Pi=1-zeta; sigma(zeta)=zeta^(1+a).
U^N=X, V^q=zeta*Y, UV=zeta^(a/q)*VU. X,Y remain indeterminates.

(1) In characteristic p modulo Pi^M, check the V^0 U^j zeta^0 projection
    under conjugation by U,V,Pi on the full small monomial bases. Check
    theta(AB)=theta(BA) on sparse Laurent sums, including negative exponents.
(2) Use Z^L=0 with p|L so that differentiation on this quotient is legal.
    Test d=1+Pi^(M-1) x*f/(1+x*f), x=U^j, f=Z*g(Z^p), directly, including
    the projection of (partial_Z d) d^-1 and separation of the samples.
(3) Independently compute the exact cyclotomic splitting determinant for d
    before reduction and its first norm correction as a polynomial in w=X*f^p.
    Use the full determinant of the numerator, then truncate the correction
    modulo w^8. No numerical p-adic approximations are used.
(4) For the field-norm proof used in Section 2, compute the complete norm
    polynomial of 1+Pi^t*T exactly at the last break and one correction
    level. Also verify the first terms of the Artin-Schreier solution.
These tests do not establish the infinite lifting argument, the extension
to arbitrary fractions, unramified descent, or the classification theorem.
"""
from collections import Counter
from functools import lru_cache
from itertools import product
from math import comb
from random import Random


def check(condition, *details):
    if not condition:
        raise AssertionError(details)


class Block:
    def __init__(self, p, r, s, k):
        self.par = p, r, s, k
        self.p, self.r, self.s, self.k = self.par
        self.a = p**r
        self.e, self.q = p**s, p**k
        self.N = self.e*self.q
        self.j = self.N//p
        self.M = p**(r+s-1)
        self.L = 4*p

    # A key (b,v,u,t) denotes zeta^b V^v U^u Z^t. We allow unrestricted
    # lifts of the V,U exponents and extract the central powers when needed.
    @lru_cache(None)
    def action(self, u):
        return pow(1+self.a, u, self.M*self.q)

    def keymul(self, left, right):
        b,v,u,t = left
        c,h,i,z = right
        d = self.action(u)
        return ((b+d*c+((d-1)//self.q)*h) % self.M, v+h, u+i, t+z)

    def mul(self, A, B):
        out = Counter()
        for m, a in A.items():
            for n, b in B.items():
                if m[3]+n[3] < self.L:
                    out[self.keymul(m,n)] += a*b
        return {m:a%self.p for m,a in out.items() if a%self.p}

    def theta(self, A):
        out = Counter()
        for (b,v,u,t), value in A.items():
            y, vr = divmod(v, self.q)
            x, ur = divmod(u, self.N)
            if not vr and ur == self.j and not (b+y)%self.M:
                out[x,y,t] += value
        return {m:a%self.p for m,a in out.items() if a%self.p}

    @lru_cache(None)
    def pi_factor(self, u):
        # Pi/(1-zeta^d) with d=sigma^u, using d*d' = 1 mod p*M.
        # Compute the geometric sum before reduction of the zeta exponents.
        d = pow(1+self.a, u, self.M*self.p)
        inv = pow(d, -1, self.M*self.p)
        h = Counter((d*i)%self.M for i in range(inv))
        g = Counter(i%self.M for i in range(d))
        pair = Counter()
        for i,v in h.items():
            for j,w in g.items():
                pair[(i+j)%self.M] += v*w
        check({i:v%self.p for i,v in pair.items() if v%self.p} == {0:1},
              'Pi factor', self.par, u)
        return {i:v%self.p for i,v in h.items() if v%self.p}

    def conjugations(self):
        count = 0
        for b,v,u in product(range(self.M),range(self.q),range(self.N)):
            m = b,v,u,0
            expected = self.theta({m:1})
            for g, gi in [((0,0,1,0),(0,0,-1,0)), ((0,1,0,0),(0,-1,0,0))]:
                got = self.keymul(self.keymul(g,m),gi)
                check(self.theta({got:1}) == expected, 'conjugation',self.par,g,m)
                count += 1
            got = {((b+i)%self.M,v,u,0):c for i,c in self.pi_factor(u).items()}
            check(self.theta(got)==expected, 'Pi conjugation',self.par,m)
            count += 1
        return count

    def products(self, rng, count=40):
        # Include matched pairs to force nonzero evaluations at large N.
        nonzero = 0
        for _ in range(count):
            A,B = Counter(),Counter()
            for i in range(14):
                b,v,u,t = (rng.randrange(self.M),rng.randrange(-2*self.q,2*self.q),
                           rng.randrange(-2*self.N,2*self.N),rng.randrange(self.L))
                left = b,v,u,t
                h = rng.randrange(-2,3)*self.q-v
                j = rng.randrange(-2,3)*self.N+self.j-u
                y = (v+h)//self.q
                d = self.action(u)
                c = (-b-y-((d-1)//self.q)*h)*pow(d,-1,self.M)%self.M
                right = c,h,j,rng.randrange(self.L-t)
                check(self.theta({self.keymul(left,right):1}) ==
                      self.theta({self.keymul(right,left):1}) != {},
                      'matched product',self.par,left,right)
                A[left] += rng.randrange(1,self.p)
                B[right] += rng.randrange(1,self.p)
            ab = self.theta(self.mul(A,B))
            ba = self.theta(self.mul(B,A))
            check(ab==ba, 'trace',self.par,ab,ba)
            nonzero += bool(ab)
        check(nonzero == count, 'sampled zero trace',self.par,nonzero)
        return count

    def detectors(self):
        p,L,M = self.p,self.L,self.M
        one = {(0,0,0,0):1}
        pin = {(i,0,0,0):(-1)**i*comb(M-1,i)%p for i in range(M)}
        check(all(x==1 for x in pin.values()), 'Pi power',self.par)
        seen = set()
        for values in product(range(p),repeat=3):
            f = {(0,0,0,1+i*p):v for i,v in enumerate(values) if v}
            xf = self.mul({(0,0,self.j,0):1},f)
            # Expand C by geometric series with nilpotent parameter Z.
            C = Counter()
            term = xf
            sign = 1
            while term:
                for key,v in term.items():
                    C[key] += sign*v
                term = self.mul(term,xf)
                sign *= -1
            error = self.mul(pin,C)
            d = {**one, **error}
            inv = {**one, **{m:-v for m,v in error.items()}}
            deriv = {(b,v,u,t-1):t*c%p for (b,v,u,t),c in d.items() if t%p}
            # Every term in error and deriv contains the same Pi^(M-1);
            # multiply out for one dense sample, and exploit square-zero
            # for all others (j divisible by e, so U^j fixes Pi).
            check(self.mul(pin,pin)=={}, "square-zero", self.par)
            if values == (1,1,1):
                check(self.mul(d,inv)==one, 'inverse',self.par)
                check(self.mul(deriv,inv)==deriv, 'log differential',self.par)
            got = self.theta(deriv)
            # Compare by multiplying by 1+X*f^p in central coordinates.
            lhs = Counter(got)
            for (x,y,t), c in got.items():
                for (_,_,_,z),a in f.items():
                    if t+p*z<L:
                        lhs[x+1,y,t+p*z] += c*pow(a,p,p)
            lhs = {key:c%p for key,c in lhs.items() if c%p}
            rhs = {(0,0,t-1):t*c%p for (_,_,_,t),c in f.items()}
            check(lhs==rhs, 'detection',self.par,values,lhs,rhs)
            seen.add(tuple(sorted(got.items())))
        check(len(seen)==p**3,'separation',self.par)
        return len(seen)


# Integral ring Z[zeta] with zeta^(p*M)=1, reduced by Phi_(p*M) at each step.
class Exact:
    def __init__(self,B):
        self.B = B
        self.p,self.M = B.p,B.M
        self.degree = self.M*(self.p-1)
        self.order = self.M*self.p

    def reduce(self,raw):
        out = Counter()
        for a,v in raw.items():
            a %= self.order
            if a<self.degree:
                out[a]+=v
            else:
                for i in range(self.p-1):
                    out[a-self.degree+i*self.M]-=v
        return {a:v for a,v in out.items() if v}

    def mul(self,x,y):
        t = Counter()
        for a,c in x.items():
            for b,d in y.items():
                t[a+b]+=c*d
        return self.reduce(t)

    def conjugate(self,x,i):
        return self.reduce({(a*pow(1+self.B.a,i,self.order))%self.order:c
                            for a,c in x.items()})

    def pi_power(self,n):
        return self.reduce({a:(-1)**a*comb(n,a) for a in range(n+1)})

    def determinant(self, correction=None):
        B = self.B
        # U^j in the N-by-N cyclic splitting matrix has j disjoint
        # p-cycles. Each cycle wraps once, and sigma^j fixes coefficients.
        # The numerator is 1+(1+Pi^(M-1))*U^j*f.
        base = Counter(self.pi_power(B.M-1))
        base[0] += 1
        coeff = {0:1}
        for _ in range(self.p):
            coeff = self.mul(coeff,base)
        out = [{0:1}]
        for i in range(B.j):
            x = self.conjugate(coeff,i)
            out.append({})
            for j in range(len(out)-1,0,-1):
                t = Counter(out[j])
                for a,v in self.mul(out[j-1],x).items():
                    t[a] -= (-1)**self.p*v
                out[j]=self.reduce(t)
        if correction is not None:
            L = len(correction)
            out = (out+[{}]*L)[:L]
            b = self.pi_power(B.M-1+B.e)
            # Diagonal splitting matrix of 1+Pi^(M-1+e)*C(w), where
            # the correction polynomial C has zero constant term.
            for i in range(B.N):
                x = self.conjugate(b,i)
                multiple = [self.mul(x,y) for y in out]
                for j in range(1,L):
                    t = Counter(out[j])
                    for k in range(1,j+1):
                        if correction[k]:
                            for a,v in multiple[j-k].items():
                                t[a]+=v*correction[k]
                    out[j]=self.reduce(t)
        # Subtract the denominator (1-(-1)^p*w)^j.
        for j in range(min(B.j+1,len(out))):
            t = Counter(out[j])
            t[0]-=comb(B.j,j)*(-(-1)**self.p)**j
            out[j]=self.reduce(t)
        return out

    def grade(self,polynomial,height):
        B=self.B
        order0 = self.order//B.e
        deg0 = self.degree//B.e
        block = self.M//B.e
        out=[]
        for idx,elem in enumerate(polynomial):
            check(not any(a%B.e for a in elem),'noncentral',B.par,idx)
            seq = [elem.get(i*B.e,0) for i in range(deg0)]
            # Divide repeatedly by pi=1-zeta^e, using the cyclotomic
            # polynomial in zeta^e to set the value at 1 equal to zero.
            for step in range(height):
                q,rem=divmod(sum(seq),self.p)
                check(rem==0,'insufficient height',B.par,idx,height,step)
                acc = 0
                for i in range(deg0):
                    acc += seq[i] - (q if i%block==0 else 0)
                    seq[i] = acc
                check(acc==q and order0==deg0+block,'division', B.par)
            out.append(sum(seq)%self.p)
        return out

    def ordinary_norm(self):
        """Exact ordinary norm of 1+Pi^t*T in the proof, T fixed by sigma."""
        B, p = self.B, self.p
        D = B.s * (p-1)*p**(B.r-1)+p**(B.r-1)-1
        for l in (0,1):
            t = B.M-1+l*B.e
            beta = self.pi_power(t)
            coeff = [{0:1}]
            for i in range(B.e):
                x = self.conjugate(beta,i)
                coeff.append({})
                for j in range(len(coeff)-1,0,-1):
                    v = Counter(coeff[j])
                    v.update(self.mul(coeff[j-1],x))
                    coeff[j] = self.reduce(v)
            coeff[0] = {}
            got = self.grade(coeff,D+l)
            expected = [0]*(B.e+1)
            expected[1] = got[1]
            if l == 0:
                expected[p] = (-got[1])%p
            check(got[1] and got==expected, 'ordinary norm grade', B.par, l, got)
        # C=sum_i (J*Z*g(Z^p))^(p^i), J^p=X. Index by J-power,
        # Z-power before rewriting in X. Work modulo Z^(6p).
        L = 6*p
        rhs = {(1,1+p*j): (j+1)%p for j in range(5) if (j+1)%p}
        C = {}
        for (j,z),v in rhs.items():
            while z<L:
                C[j,z] = v
                j,z = j*p,z*p
        residual = Counter(C)
        for (j,z),v in C.items():
            if z*p<L:
                residual[j*p,z*p] -= v
        check({a:v%p for a,v in residual.items() if v%p}==rhs,
              'Artin-Schreier',B.par)
        dz = {(j,z-1):z*v%p for (j,z),v in C.items() if z%p}
        check(dz=={(1,z-1):v for (j,z),v in rhs.items()}, 'derivative', B.par)

    def first_step(self, length=8):
        B=self.B
        H=(B.s+B.k)*(self.p-1)*self.p**(B.r-1)+self.p**(B.r-1)-1
        num=self.determinant()
        # Divisibility by pi^(H+1) verifies initial cancellation.
        leading=self.grade(num,H+1)
        leading=(leading+[0]*length)[:length]
        den=[comb(B.j,i)*(-(-1)**self.p)**i for i in range(length)]
        quotient=[]
        for i in range(length):
            quotient.append((leading[i]-sum(quotient[i-j]*den[j]
                                              for j in range(1,i+1)))%self.p)
        correction=[(-(-1)**(B.s+B.k)*v)%self.p for v in quotient]
        check(not correction[0], 'constant term', B.par)
        residual=self.determinant(correction)
        self.grade(residual,H+2)
        return int(any(correction))


def main():
    rng=Random(761001)
    params=[(2,2,1,1),(2,2,2,2),(2,3,2,1),(3,1,1,1),(3,1,2,1),
            (3,2,1,2),(3,2,2,2),(5,1,1,1),(5,1,2,1)]
    total=Counter()
    for par in params:
        B=Block(*par)
        counts=Counter(conjugations=B.conjugations(), traces=B.products(rng),
                       detectors=B.detectors())
        counts['nonzero_correction']=Exact(B).first_step()
        counts['exact_norms']=1
        Exact(B).ordinary_norm()
        counts['ordinary_grades']=2
        counts['AS_derivatives']=1
        total.update(counts)
        print(par,'N=',B.N,dict(counts),flush=True)
    print('PASS', dict(total))


if __name__=='__main__':
    main()
