#!/usr/bin/env python3
"""Reproduce finite checks for the two-element fixed-points preprint."""
from itertools import combinations, product
from collections import Counter

def dot(a,b):
    return (a&b).bit_count()%2

def verify_binary_patterns():
    cases=Counter()
    for alphabet in [(-2,0,2),(-1,1)]:
        for b in product(alphabet, repeat=8):
            if b[0]<=0 or sum(b):
                continue
            q=[sum(b[k] for k in range(8) if not dot(v,k)) for v in range(1,8)]
            n0=sum(map(abs,b))+sum(abs(b[i]+b[j]) for i,j in combinations(range(8),2))+4*sum(map(abs,q))
            if n0<=64:
                cases[(alphabet,n0)]+=1
                if n0==48:
                    assert any(tuple((-1)**dot(v,k) for k in range(8))==b for v in range(1,8))
    assert set(n for (_,n) in cases)=={48,60,64}
    print("Binary graph patterns (alphabet, mandatory degree):", sorted(cases.items()))

def verify_binary_example():
    M=list(product(range(2),range(4),range(2),range(8)))
    V=list(product(range(2),[1,3,5,7]))
    cv={1:0,3:4,5:4,7:0}
    y_vec={1:0,3:1,5:2,7:3}
    masks=[]
    for x,y in V:
        for P,Q,w,m in M:
            a=b=0
            for i,(P0,Q0,w0,m0) in enumerate(M):
                if P or Q or w^(P0*x)^dot(Q0,y_vec[y]) :
                    continue
                m1=(m+y*m0+P0*cv[y]-m0)%8
                if m1==0: a|=1<<i
                if (m1-cv[y])%8==0: b|=1<<i
            masks.append((a,b))
    assert sum(a.bit_count()==128 for a,b in masks)==1
    assert sum(b.bit_count()==128 for a,b in masks)==1
    for i,(a,b) in enumerate(masks):
        assert a.bit_count()==b.bit_count()
        for c,d in masks[:i+1]:
            assert (a&c).bit_count()==(b&d).bit_count()
    assert not any(all((y-1)*z%8==cv[y] for y in [1,3,5,7]) for z in range(8))
    print("Binary example: all 524800 unordered pairs (with repetition) in the group of order 1024.")

def verify_odd_hyperplanes():
    for p in (3,5,7,11):
        nonzero_squares={x*x%p for x in range(1,p)}
        delta=next(x for x in range(1,p) if x not in nonzero_squares)
        # Form diag(1,-delta) on Y; test the trace-one correction for every nonzero normal.
        howmany=0
        for l in product(range(p), repeat=3):
            if not any(l):
                continue
            if l[0]:
                u=(pow(l[0],-1,p),0,0)
            else:
                y=(l[1],(-pow(delta,-1,p)*l[2])%p)
                q=(y[0]*y[0]-delta*y[1]*y[1])%p
                assert q!=0
                u=(0,y[0]*pow(q,-1,p)%p,y[1]*pow(q,-1,p)%p)
            assert sum(u[i]*l[i] for i in range(3))%p==1
            R=[[u[i]*l[j]%p for j in range(3)] for i in range(3)]
            assert R[1][0]==R[2][0]==0
            assert (R[1][2]+delta*R[2][1])%p==0
            howmany+=1
        print(f"Odd p={p}: {howmany} nonzero normals and trace-one corrections verified.")

if __name__=="__main__":
    verify_binary_patterns()
    verify_binary_example()
    verify_odd_hyperplanes()

