#!/usr/bin/env python3
"""Exact verification for wide Schubert boards with ten unrestricted tail rows.

Run: python verify-wide-schubert.py
Dependencies verified with Python 3, SymPy 1.14.0 and NumPy.
All certificate arithmetic uses rational numbers or Python integers.
The certificate proves coefficient nonnegativity after n=20+u, u>=0,
for all z in [0,1]; it is not a numerical root search.

The symbol t in this program is the normalized parameter tau in the paper.
No network access or external files are required.
"""
import sympy as s
from math import comb, factorial
from functools import lru_cache
t,z,n,u=s.symbols('t z n u');q=(1-t*t)/4
@lru_cache(None)
def p(j):return s.Poly(sum(s.Rational(comb(j,2*k)*comb(2*k,k),k+1)*(-q)**k*t**(j-2*k) for k in range(j//2+1)),t)
@lru_cache(None)
def E(j):return s.Poly(t,t) if j==1 else -s.Poly(q,t)*p(j-2)
@lru_cache(None)
def tail(h,mask):
 a=E(h)
 for i in range(1,h):
  if mask>>(i-1)&1:a+=E(h-i)*tail(i,mask&((1<<(i-1))-1))
 return a
import numpy as np
from itertools import combinations
import sys

def polys(r):
 D=s.Poly(2*n+1,n,t)
 Us=[s.Poly(2*(n-1),n,t),s.Poly(2*t*(2*n+1),n,t)]
 for h in range(1,r+1):
  a=s.Poly(n-h-1,n,t)
  new=s.Poly((2*(n-h)+1)*t,n,t)*Us[-1]-s.Poly(n-h+2,n,t)*Us[-2]
  Us=[v*a for v in Us]+[new];D*=a
 @lru_cache(None)
 def ratio(mask):
  if mask==0:return D
  h=mask.bit_length();sm=mask^(1<<(h-1))
  return ratio(sm)+(Us[h+1]*s.Poly(tail(h,sm).as_expr(),n,t)).exquo(s.Poly(2*t,n,t))
 return D,ratio

def bisect(B):
 d=len(B)-1;v=B.copy();L=[v[0]*(2**d)];R=[v[-1]*(2**d)]
 for j in range(1,d+1):
  v=v[:-1]+v[1:];L.append(v[0]*2**(d-j));R.append(v[-1]*2**(d-j))
 return np.array(L,dtype=object),np.array(R[::-1],dtype=object)

def certify(B,depth=0):
 if np.all(B>=0):return 1,depth
 if np.any(B[0]<0) or np.any(B[-1]<0):raise ValueError(('negative endpoint',depth))
 if depth==16:raise ValueError(('depth limit',depth))
 L,R=bisect(B);a,d=certify(L,depth+1);b,e=certify(R,depth+1);return a+b,max(d,e)

def run(r,n0,delta_den):
 assert n0>=r+2 and delta_den>=1
 D,ratio=polys(r);scale=2*4**r
 A=np.zeros((1<<r,r+2,r+1),dtype=object)
 for mask in range(1<<r):
  P=ratio(mask)*delta_den-D
  for (a,b),c in P.terms():
   assert b%2==0 and a<=r+1 and b//2<=r
   v=c*scale;assert v.q==1
   for j in range(a+1):A[mask,j,b//2]+=int(v)*comb(a,j)*n0**(a-j)
 cnt=0;leaves=0;depth=0
 for k in range(r+1):
  subs=list(combinations(range(r),k));ix={J:i for i,J in enumerate(subs)}
  W=np.stack([A[sum(1<<j for j in J)] for J in subs],axis=0)
  for h in range(k-1,-1,-1):
   for i,J in enumerate(subs):
    j=J[h]
    if j>0 and (h==0 or J[h-1]<j-1):W[i]+=W[ix[J[:h]+(j-1,)+J[h+1:]]]
  samples=range(len(subs)) if r<=6 else set([0,len(subs)//2,len(subs)-1])
  for i in samples:
   J=subs[i]
   direct=sum((A[sum(1<<a for a in K)] for K in subs if all(a<=b for a,b in zip(K,J))),np.zeros_like(A[0]))
   assert np.array_equal(W[i],direct)
  B=np.zeros((r+1,len(subs),r+2),dtype=object)
  for b in range(r+1):
   for j in range(b+1):B[b]+=W[:,:,j]*(factorial(j)*factorial(r-j)*comb(b,j))
  a,d=certify(B);leaves+=a;depth=max(depth,d);cnt+=len(subs)
 print('PASS',r,n0,'delta=1/'+str(delta_den),'flags',cnt,'leaves',leaves,'depth',depth,flush=True)

def counterexample():
 N=16;mask=85
 D,R=polys(7);P=s.Poly(R(mask).as_expr().subs(n,N),t);den=D.as_expr().subs(n,N)
 b=s.Rational(1,10)
 upper=P.eval(0)+sum(max(c,0)*b**e for (e,),c in P.terms() if e)
 assert den>0 and upper<0
 assert p(N).eval(0)>0 and p(N).eval(b)<0
 print('COUNTEREXAMPLE n=16 omitted distances {1,3,5,7}, ratio upper',upper/den,flush=True)


# Independent check: compute closed Motzkin walks directly, not by excursion decomposition.
def direct_H(N, mask):
    v = [s.Poly(1,t)]
    T = s.Poly(t,t); Q = -s.Poly(q,t); zero=s.Poly(0,t)
    for j in range(1,N+1):
        nxt=[zero]*(len(v)+1)
        for h,a in enumerate(v):
            nxt[h]+=T*a
            nxt[h+1]+=a
            if h: nxt[h-1]+=Q*a
        if j<N and not (mask >> (N-j-1) & 1): nxt[0]=zero
        v=nxt
    return v[0]

def independent_check():
    import random
    rng=random.Random(20261129); count=0
    for r,Ns in [(3,[5,7,12]),(4,[6,10,16]),(7,[16]),(10,[20,22])]:
        D,R=polys(r)
        for N in Ns:
            d=s.Poly(D.as_expr().subs(n,N),t)
            base=direct_H(N,0);assert base==-s.Poly(q,t)*p(N-2)
            for m in (range(1<<r) if r<=4 else sorted(set([0,85,(1<<r)-1]+[rng.randrange(1<<r) for _ in range(12)]))):
                if m>=1<<r:continue
                h=direct_H(N,m)
                P=s.Poly(R(m).as_expr().subs(n,N),t)
                assert (d*h-P*base).rem(p(N)).is_zero,(r,N,m)
                count+=1
    print('Independent direct Motzkin DP / quotient identity:',count,'PASS',flush=True)


def independent_zeta_check(r=10):
    """Encode distinct basis elements by distinct bits and check every ideal.

    Every sum uses nonnegative integer coefficients; comparing to the exact
    bitset verifies both membership and multiplicity in this transform.
    """
    count = 0
    for k in range(r+1):
        subs=list(combinations(range(r),k))
        ix={J:i for i,J in enumerate(subs)}
        base=1 << (r+1)
        values=[base**i for i in range(len(subs))]
        summed=values.copy()
        for h in range(k-1,-1,-1):
            for i,J in enumerate(subs):
                j=J[h]
                if j>0 and (h==0 or J[h-1]<j-1):
                    K=J[:h]+(j-1,)+J[h+1:]
                    summed[i]+=summed[ix[K]]
        for i,J in enumerate(subs):
            expected=sum(values[j] for j,K in enumerate(subs)
                         if all(a<=b for a,b in zip(K,J)))
            assert summed[i]==expected,(k,J)
            count+=1
    print('Independent principal-ideal transform:',count,'PASS',flush=True)

if __name__ == '__main__':
    import platform
    print('Python',platform.python_version(),'SymPy',s.__version__,
          'NumPy',np.__version__,flush=True)
    counterexample()
    run(10,20,4)
    independent_check()
    independent_zeta_check()
