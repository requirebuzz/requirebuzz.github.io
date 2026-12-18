from itertools import combinations, permutations, product
from math import ceil

def sgn(p):
    return sum(x>y for i,x in enumerate(p) for y in p[i+1:])%2

def sharp_example(n,q):
    blocks=[tuple(range(i,min(i+q,n))) for i in range(0,n,q)]
    group=[]
    for order in permutations(range(len(blocks))):
        if any(len(a)!=len(blocks[j]) for a,j in zip(blocks,order)): continue
        for images in product(*(list(permutations(blocks[j])) for j in order)):
            loc=[[blocks[j].index(x) for x in a] for j,a in zip(order,images)]
            word=sum(images,())
            group.append((word,sum(map(sgn,loc))%2))
    ev=[p for p,z in group if z==0]
    od=[p for p,z in group if z==1]
    # A two-red-point test forces any colour closure candidate to belong to W.
    # Its parity is detected by this single colouring with named colours.
    colours=tuple(i for b in blocks for i in range(len(b)))
    assert all(any(colours[p[i]]!=colours[i] for i in range(n)) for p in od)
    k=n-ceil(n/q)
    if k>1:
        for I in combinations(range(n),k-1):
            words={tuple(p[i] for i in I) for p in ev}
            assert all(tuple(p[i] for i in I) in words for p in od)
        assert any(any(tuple(p[i] for i in I) not in {tuple(g[i] for i in I) for g in ev} for p in od) for I in combinations(range(n),k))
    return k
for n in range(2,8):
    for q in range(2,min(5,n)+1):
        print(f'n={n} q={q} threshold={sharp_example(n,q)}')
