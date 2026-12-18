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

def check(key,coef,stats):
    c,g,h,z,s,v,w,r=coef
    k,L,K,umax,D=row_data(key)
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
            q={0:0,-1:1/(2-L),1:Q(1,2),2:-1/(2*k-1)}[mode]
            def T(u):return {0:0,-1:(1-L-L*u)/(2-L),1:Q(1,2),2:2*k/(2*k-1)}[mode]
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
            for num,den in [(lambda u:D,lambda u:1),(cap1,lambda u:1),(lambda u:u+beta,lambda u:u)]+([(lambda u:1,lambda u:1)] if mode==1 else []):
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
                if l>23:raise ValueError(key,mode,float(x),float(y))
                aa,bb=map(list,zip(*[divide(v) for v in tests]))
                todo.extend([(x,(x+y)/2,aa,l+1),((x+y)/2,y,bb,l+1)])

bounds={
'239':(794,(804,725,591),(2572,3143,3572)),
'248':(769,(808,665,573),(2572,3448,3688)),
'257':(755,(811,621,575),(2572,3616,3733)),
'266':(750,(812,591,591),(2572,3710,3710)),
'338':(728,(705,705,530),(3143,3143,3665)),
'347':(679,(698,624,509),(3143,3423,3699)),
'446':(600,(601,601,495),(3409,3409,3660))}
def phi(a,b,c):
    assert a+b+c==28 and all(t%2==0 and t>=0 for t in (a,b,c))
    i,j,k=a//2,b//2,c//2
    return Q(C(i+j,i)*C(i+k,i),C(14,i))

def row_data(key):
    s,h,d=bounds[key[:3]]
    ks=tuple(map(int,key[:3]))
    cap=dict(zip(ks,d))
    ha=dict(zip(ks,h))
    y=int(key[5:])//2
    ls=list(ks);ls.remove(y)
    a,c=ls
    L=2/(phi(2*a,2*y,2*c)/phi(2*a+2,2*y-2,2*c)+phi(2*a,2*y,2*c)/phi(2*a,2*y-2,2*c+2))
    K=sum(i*(15-i)-14*(1-Q(ha[i],1000)**2) for i in ls)/2
    U=sum(Q({2:1858,3:2572,4:3143,7:3699}[i],1000) for i in ls)/2
    return Q(14-y,2),L,K,U,Q(cap[y],1000)
