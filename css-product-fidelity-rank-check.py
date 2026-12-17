from itertools import product

def wedge(i,x):
    a,b,c=((x>>j)&1 for j in range(3))
    return (2*c+b,4*c+a,4*b+2*a)[i]
def maps(x):
    a,b,c=(wedge(i,x) for i in range(3))
    return a,b,c,a^b^c
B=list(zip(*(maps(x) for x in range(8))))
factors=[]
for arg in B:
    S=set(arg)
    factors.append([{0}]+[{0,a} for a in sorted(S-{0})]+[S])
D=[maps(x) for x in range(8)]
scores=[]
for factors_u in product(*factors):
    U=list(product(*factors_u))
    c=sum(not (u[0]^u[1]^u[2]^u[3]) for u in U)
    d=sum(all(x in u for x,u in zip(v,factors_u)) for v in D)
    scores.append((8*c*d,len(D)*len(U)))
assert len(scores)==625 and all(a<=b for a,b in scores) and any(a==b for a,b in scores)
print("625 block subspaces checked; maximum squared overlap = 1/8")
