"""Check the scalar estimates using rational Bernstein coefficients."""
from fractions import Fraction as Q
from math import comb as C

def coeff(f):
    # Ordinary coefficients, degree <=4.
    v=[f(Q(i)) for i in range(5)]
    h=[Q(1)]
    p=[Q(0)]*5
    for i in range(5):
        for k,t in enumerate(h):p[k]+=v[0]*t
        v=[b-a for a,b in zip(v,v[1:])]
        h=[(x-i*y)/(i+1) for x,y in zip([0]+h,h+[0])]
    assert all(sum(y*Q(x)**k for k,y in enumerate(p))==f(Q(x)) for x in range(5,9))
    return p

def bern(p,a,b):
    return [sum(p[i]*sum(C(i,k)*a**(i-k)*b**k*C(4-i,j-k) for k in range(min(i,j)+1))
                for i in range(5)) for j in range(5)]

def divide(v):
    p,q=[],[]
    v=[x/C(4,j) for j,x in enumerate(v)]
    while v:
        p.append(v[0]);q.append(v[-1])
        v=[(x+y)/2 for x,y in zip(v,v[1:])]
    return ([x*C(4,j) for j,x in enumerate(p)],[x*C(4,j) for j,x in enumerate(q[::-1])])

def check(ks,coef,L,K,umax,stats):
    c,g,h,z,s,v,w,r=coef
    k=Q(5) if ks==(3,5,5) else Q(13-ks[2],2)
    alpha=(2*k-1)*L/(2*k+1-L)
    beta=(2*k-1)*K/(8*k)
    pts=[Q(0),Q(6,5),umax]
    if w:
        assert w>0 and 0<-z/w<Q(6,5)
        pts.insert(1,-z/w)
    for a,b in zip(pts,pts[1:]):
        branches=[0] if not w else ([-1] if a==0 else [1,2])
        for mode in branches:
            # Substitute t=T(u)+q*d using the sign of z+w*u
            q={0:0,-1:1/(2-L),1:Q(1,2),2:Q(-1,9)}[mode]
            def T(u):return {0:0,-1:(1-L-L*u)/(2-L),1:Q(1,2),2:Q(10,9)}[mode]
            def A(u):return -h-v*u-q*(z+w*u)
            def B(u):return c+g*u+s*u*u+(z+w*u)*T(u)+(r if a>=Q(6,5) else 0)
            if not a:assert B(0)<0
            lower=int(mode==2)
            # Test G at the lower bound and derivative there.
            def low(u):return u*u+lower*(A(u)-B(u))
            def der(u):return 2*lower*A(u)-B(u)
            def disc(u):return 4*u*u*A(u)-B(u)**2
            fs=[low,der,A,disc]
            def cap1(u):return 1+alpha*u
            for num,den in [(cap1,lambda u:1),(lambda u:u+beta,lambda u:u)]+([(lambda u:1,lambda u:1)] if mode==1 else []):
                fs.extend([lambda u,n=num,d=den:u*u*d(u)**2+A(u)*n(u)**2-B(u)*n(u)*d(u),
                           lambda u,n=num,d=den:B(u)*d(u)-2*n(u)*A(u)])
            todo=[(a,b,[bern(coeff(fn),a,b) for fn in fs],0)]
            while todo:
                x,y,tests,l=todo.pop()
                ok=[min(v)>=0 for v in tests]
                if ok[0] and ((ok[2] and (ok[1] or ok[3])) or any(
                       ok[i] and (ok[i+1] or max(tests[2])<=0) for i in range(4,len(ok),2))):
                    stats.append(l)
                    continue
                if l>23:raise ValueError(ks,mode,float(x),float(y))
                aa,bb=map(list,zip(*[divide(v) for v in tests]))
                todo.extend([(x,(x+y)/2,aa,l+1),((x+y)/2,y,bb,l+1)])

params={(3,3,7):(Q(49,40),Q('26.1893'),Q(33,13)),
        (3,4,6):(Q(96,85),Q('28.8456'),Q(73,26)),
        (3,5,5):(Q(11,16),Q('33.196'),Q('3.262')),
        (4,4,5):(Q(1),Q('31.2237'),Q(40,13))}
