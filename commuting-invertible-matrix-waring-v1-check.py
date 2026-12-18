from itertools import product
def test(q,k):
    Z=(1,0,0,1)
    mats=list(product(range(q),repeat=4))
    def mul(M,N):
        a,b,c,d=M; e,f,g,h=N
        return tuple(t%q for t in (a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h))
    def power(M):
        T=Z
        for i in range(k): T=mul(M,T)
        return T
    units={M:power(M) for M in mats if (M[0]*M[3]-M[1]*M[2])%q}
    U=set(); C=set()
    for M,P in units.items():
        for N,Q in units.items():
            V=tuple((x+y)%q for x,y in zip(P,Q))
            U.add(V)
            if mul(M,N)==mul(N,M): C.add(V)
    def field(e):
        if e==1: return [(a,0) for a in range(q)], lambda x,y:(x[0]*y[0]%q,0)
        def mm(x,y):
            a,b=x;c,d=y
            return ((a*c-b*d)%q,(a*d+b*c-(q==2)*b*d)%q)
        return list(product(range(q),repeat=2)),mm
    def allowed(e,alpha):
        F,mm=field(e);P=set()
        for x in F[1:]:
            y=(1,0)
            for _ in range(k): y=mm(x,y)
            P.add(y)
        return any(((alpha[0]-a)%q,(alpha[1]-b)%q) in P for a,b in P)
    def good(r,alpha,hist):
        D=1;h=k
        while h%q==0: D*=q;h//=q
        target=tuple(hist)
        G=[]
        for e in range(1,2//r+1):
            if not allowed(r*e,alpha):continue
            for t in range(1,2//(r*e)+1):
                L,u=divmod(t,D)
                g=(e*(u*(L+1==1)+(D-u)*(L==1)),
                   e*(u*(L+1==2)+(D-u)*(L==2)))
                G.append(g)
        reachable={(0,0)}
        for _ in range(2):
            reachable|={(a+x,b+y) for a,b in reachable for x,y in G if a+x<=target[0] and b+y<=target[1]}
        return target in reachable
    def predicts(M):
        a,b,c,d=M;T=(a+d)%q;N=(a*d-b*c)%q
        R=[t for t in range(q) if (t*t-T*t+N)%q==0]
        if len(R)==2:return all(good(1,(t,0),(1,0)) for t in R)
        if len(R)==1:
            t=R[0];return good(1,(t,0),(2,0) if M==(t,0,0,t) else (0,1))
        F,mm=field(2)
        x=next(x for x in F if tuple((s-T*t+u)%q for s,t,u in zip(mm(x,x),x,(N,0)))==(0,0))
        return good(2,x,(1,0))
    prediction={M for M in mats if predicts(M)}
    assert C==prediction,(q,k,C-prediction,prediction-C)
    return len(C),len(U)
for q in (2,3):
    print(q, [test(q,k) for k in (1,2,3,4,6,12)])
