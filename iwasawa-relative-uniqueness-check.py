"""Finite checks for the witness in Section 7 of Relative-Iwasawa.tex.

Python 3, standard library.  This checks the finite group, its representation,
the idempotent, and the pairing.  The leading-term argument in the paper is
needed for nontriviality in the fraction algebra.
"""
from collections import Counter
from itertools import product, permutations

def dot(a,b):
    return (a & b).bit_count() % 2

P = list(product(range(4), range(4), range(2)))
V = list(product(range(4), repeat=2))
one = (0,0,0)
z = (0,0,1)

def mul(g,h):
    a,b,c = g
    x,y,w = h
    return (a^x,b^y,c^w^dot(a,y))

def inv(g):
    a,b,c = g
    return (a,b,c^dot(a,b))

def bracket(g,h):
    return mul(mul(g,h),mul(inv(g),inv(h)))

def matrix(g):
    a,b,c = g
    return tuple(tuple((-1)**(c^dot(b,t)) if s==(t^a) else 0
                       for s in range(4)) for t in range(4))

def mm(A,B):
    return tuple(tuple(sum(x*y for x,y in zip(row,col)) for col in zip(*B))
                 for row in A)

def det(A):
    return sum((-1)**sum(v>w for i,v in enumerate(s) for w in s[i+1:])
               * A[0][s[0]] * A[1][s[1]] * A[2][s[2]] * A[3][s[3]]
               for s in permutations(range(4)))

def conv(a,b,m):
    v = {g:0 for g in P}
    for x,y in product(P,repeat=2):
        v[mul(x,y)] += a[x]*b[y]
    return {g:v[g]%m for g in P}

def representation(a,m):
    return tuple(tuple(sum(a[g]*matrix(g)[i][j] for g in P)%m
                 for j in range(4)) for i in range(4))

def linear(a,v,m):
    x,y = v
    return sum(a[g]*(-1)**(dot(x,g[0])^dot(y,g[1])) for g in P)%m

def alternating_ranks():
    counts=Counter()
    for six in product(range(2),repeat=6):
        B=[[0]*4 for _ in range(4)]
        it=iter(six)
        for i in range(4):
            for j in range(i+1,4):
                B[i][j]=B[j][i]=next(it)
        rad=sum(all(sum(x*y for x,y in zip(row,v))%2==0 for row in B)
                for v in product(range(2),repeat=4))
        counts[4-(rad.bit_length()-1)]+=1
    return counts

def main():
    assert all(mul(mul(g,h),t)==mul(g,mul(h,t))
               for g,h,t in product(P,repeat=3))
    assert all(mul(g,inv(g))==one==mul(inv(g),g) for g in P)
    assert {g for g in P if all(bracket(g,h)==one for h in P)}=={one,z}
    assert all(matrix(mul(g,h))==mm(matrix(g),matrix(h))
               for g,h in product(P,repeat=2))
    assert all(bracket(g,h)==(0,0,dot(g[0],h[1])^dot(g[1],h[0]))
               for g,h in product(P,repeat=2))
    assert all(any(bracket(v+(0,),w+(0,))==z for w in V)
               for v in V if v!=(0,0))
    print('group order 32, 32768 triples, 1024 representation products, radical size 1')
    # Hensel lift of i = 2 modulo 5
    i=2
    for j in range(1,12):
        m=5**j
        if j>1:
            i=next(i+t*(m//5) for t in range(5) if (pow(i+t*(m//5),2)+1)%m==0)
        f={g:((-1)**g[2]*pow(8,-1,m))%m if g[0]==0 else 0 for g in P}
        u={g:(int(g==one)+(i-1)*f[g])%m for g in P}
        assert conv(f,f,m)==f
        assert all(linear(f,v,m)==0 and linear(u,v,m)==1 for v in V)
        assert representation(f,m)==tuple(tuple(int(a==b==0) for b in range(4))
                                           for a in range(4))
        d=det(representation(u,m))%m
        assert d==i and pow(d,4,m)==1 and pow(d,2,m)==m-1 and d not in (1,m-1)
    print('moduli 5^1 to 5^11: f^2=f, ranks 0 (16 linear), 1 (degree 4), det(u)=i')
    counts=alternating_ranks()
    assert counts=={0:1,2:35,4:28}
    print('64 alternating forms over F2^4, counts by rank',dict(sorted(counts.items())))
    print('witness h=4, e=2, q=2')

if __name__=='__main__':
    main()
