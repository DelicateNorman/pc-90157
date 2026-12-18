"""Exact replay in transfer weights and complementary cubics; run without -O."""
from functools import cache
from itertools import combinations
from math import comb as C
from pathlib import Path
import gzip
import json
from replayrange26 import R, choose, Sum, unit, excess
try:
    from gmpy2 import gcd, mpz as Z
except ImportError:
    from math import gcd
    Z=int


def test_signs(d,vec):
    if not d:return
    if d==1:
        assert vec[0]>0
        return
    # Integer scaled Schur complement, with content removed after each step.
    h=iter(vec)
    A=[[0]*d for _ in range(d)]
    for i in range(d):
        for j in range(i+1):A[i][j]=A[j][i]=next(h)
    while A:
        p=A[-1][-1]
        assert p>0
        A=[[p*x-a[-1]*A[-1][j] for j,x in enumerate(a[:-1])] for a in A[:-1]]
        if A:
            common=gcd(*(gcd(*r) for r in A))
            if common>1:A=[[x//common for x in r] for r in A]




def blocks(m,ordinary=False):
    edge=R(22,5)
    caps=[R(j*(m-j+1),m) for j in (m-6,m-7,13,6,7,m-13)]
    if not ordinary:caps[2]-=R(400,m*m)
    k=7
    c=(6,k,m-6-k)
    n=m*2
    b=tuple(2*j for j in c)

    @cache
    def W(i,j,s):
        i,j=sorted((i,j))
        assert i!=j
        if s==0:return unit-sum(W(i,j,t) for t in range(1,b[i]+1))
        return Sum({(i,j,s):1})

    @cache
    def T(i,j,h):
        i,j=sorted((i,j))
        if i==j:
            t=min(h,b[i]-h)
            return Sum({(i,t):1}) if t else unit
        return sum(W(i,j,s)*sum((-1)**t*C(b[i]-s,t)*C(b[j]-s,t)*C(s,h-t)
                               for t in range(h+1)) for s in range(b[i]+1))

    @cache
    def transfer(i,j,h,cross=False):
        # Remove h from i; cross uses both removals.
        a,d=b[i],b[j]
        if i==j:
            return sum(T(i,j,s)*((-1)**s*C(s if cross else a-s,h)) for s in range(a-h+1))
        return sum(W(i,j,s)*(C(a-s,h-s)*C(a+d-s-h,a-s if cross else d-s)
                              *((-1)**s if cross else 1)) for s in range(min(h,d)+1))

    def Q(i,j,h):
        return sum(T(i,j,s)*R((-1)**(s-h)*C(s,h)**2,C(n-b[i]-b[j]+s+h+1,s-h))
                   for s in range(h,b[i]+1))

    @cache
    def M(i,j,h):
        return sum(T(i,j,h-s)*R((-1)**s*C(b[i]-h+s,s)*C(b[j]-h+s,s),
                               C(n-2*h+s+1,s)) for s in range(h+1))

    def phi(*parts):
        a,b0,d=sorted(parts)
        return R(C(m-b0,a)*C(m-d,a),C(m,a))
    f=phi(*c)
    F=transfer(1,0,0)
    gap=F-unit*f

    def upper(i,j,h,x,y):
        return transfer(i,j,h)*(x*x)+transfer(j,i,h)*(y*y)+transfer(i,j,h,True)*(2*x*y)

    def gram(a,h,x,y,z):
        i,j=sorted(set(range(3))-{a})
        p=m-c[a]
        d=C(2*p,h)
        q=x*C(b[i],h)+y*C(b[j],h)
        g=upper(i,j,h,x,y)
        value=(g-F*R(q*q,d))*R(1,f)+unit*R((q+z*d)**2,d)
        charge=phi(h//2,c[a],p-h//2)
        if h==2:charge=caps[a]
        purity=sum(T(a,a,s)*choose(n-2*b[a],h-s) for s in range(h+1))
        cost=T(i,i,h)*(x*x)+T(j,j,h)*(y*y)+T(i,j,h)*(2*x*y)+purity*(z*z)
        cost+=transfer(i,a,b[i]-h)*(2*z*x)+transfer(j,a,b[j]-h)*(2*z*y)
        return value-cost*R(1,charge)

    def gram2(a,x,y):
        i,j=sorted(set(range(3))-{a})
        z=-R(x*c[i]*(c[i]-1)+y*c[j]*(c[j]-1),(m-c[a])*(m-c[a]-1))
        return gram(a,2,x,y,z)

    def move(i,j,h):
        parts=list(c)
        parts[i]-=h//2
        parts[j]+=h//2
        x,y,z=sorted(parts)
        if sorted(parts)==sorted(c):return R(1)
        if x<=3 or x+y<=12 or (x,y) in ((4,9),(5,8)):return phi(*parts)/f
        assert i==2 and h==2 and (x,y) in ((7,7),(6,8))

    for i in range(3):yield 0,[sum(T(i,z,1) for z in range(3))-unit*b[i]]
    for i in (0,1):yield 0,[transfer(i,2,0)-F]
    yield 1,[gap]
    for i,j in combinations(range(3),2):
        for h in range(1,b[i],2):
            yield 1,[W(i,j,h)]
            yield 1,[Q(i,j,h)]
    yield 1,[unit]
    for i in (0,1):
        for h in (4,6):
            for t in (0,1):
                yield 1,[transfer(t,2,b[t]-h)*move(i,2,h)-T(i,t,h)]

    def quad(dim,g):
        def ev(*indices):
            return g(*[indices.count(i) for i in range(dim)])
        diag=[ev(i) for i in range(dim)]
        return dim,[diag[i] if i==j else ev(i,j)-diag[i]-diag[j]
                    for i in range(dim) for j in range(i+1)]

    for h in range(1,13):
        positions=3 if 2<=h<=4 else 2
        def square(*z):
            v=list(z)
            if not h%2:
                a=h//2
                g=[C(x,a)*C(m-x,a) for x in c]
                v.insert(0,-R(sum(u*t for u,t in zip(z,g[1:])),g[0]))
            return sum(M(i,j,h)*(x*y) for i,x in enumerate(v) for j,y in enumerate(v))
        yield quad(positions-int(h%2==0),square)

    for a in range(3):
        if a<2:
            for h in (4,6):yield 1,[gram(a,h,1,0,0)]
        yield quad(2,lambda x,y:gram2(a,x,y))
        i,j=sorted(set(range(3))-{a})
        def vec(q):
            return [R(C(m-q+t,t)*C(m-4+t,q-4+t),C(m,q)) for t in (0,1)]
        A,B,Z0=map(vec,(c[i],c[j],m-c[a]))
        def det(v,w):return v[0]*w[1]-v[1]*w[0]
        yield 1,[gram(a,4,1,det(Z0,A)/det(B,Z0),det(A,B)/det(B,Z0))]

    # Cubics in I, the three U's and the first two D's.
    # For traces of order two use the split contraction and the lift.
    @cache
    def inner(i,j):
        if j<i:return inner(j,i)
        if i==0:
            if j==0:return unit*C(n,2)
            if j<=3:return unit*C(b[j-1],2)
            return unit*C(n-b[j-4],2)
        if j<=3:return T(i-1,j-1,2)
        if i<=3:return transfer(i-1,j-4,b[i-1]-2)
        s,t=i-4,j-4
        # Normal order both complements: D=I+U-lift(rho).
        v=C(n,2)+C(b[s],2)+C(b[t],2)-(n-1)*(b[s]+b[t])+b[s]*b[t]
        return unit*v+T(s,t,2)+T(s,t,1)*(n-b[s]-b[t])

    @cache
    def tr(i,j,h):
        p,q,r=sorted((i,j,h))
        return inner(q,r) if not p else Sum({('c',p,q,r):1})

    def times(x,y):
        return sum(tr(i,j,0)*(u*v) for i,u in x.items() for j,v in y.items())

    # Sum as sparse vectors (not matrix products).
    e,*u=[Sum({i:1}) for i in range(4)]
    d=[Sum({4:1}),Sum({5:1})]
    d.append(e+sum(u)-sum(d))
    H=[(e+u[a]-d[a])*R(1,2) for a in range(3)]

    def sandwich(v,L):
        return sum(tr(i,j,h)*(x*y*z)
                   for i,x in v.items() if x for j,y in v.items() if y
                   for h,z in L.items() if z) or Sum()

    g=[R(q*(m-q),m-1) for q in c]
    B=[w-e*R(q*(q-1),m*(m-1)) for w,q in zip([u[0],u[1],d[2]],(6,7,13))]
    J,K=[B[i]-B[0]*(g[i]/g[0]) for i in (1,2)]
    for a in range(3):
        i,j=sorted(set(range(3))-{a})
        def joint(x,y,z,w):
            v=R(C(c[i],2)*x+C(c[j],2)*y,C(m-c[a],2))
            t=J*z+K*w-e*v-B[0]*((x*g[i]+y*g[j]-g[a]*v)/(caps[a]*g[0]))
            q=C(b[i],2)*x+C(b[j],2)*y
            norm=upper(i,j,2,x,y)-gap*R(q*q,C(n-b[a],2))
            return norm*R(1,f)+times(t,u[i]*x+u[j]*y)*2+sandwich(t,d[a])
        yield quad(4,joint)
        yield quad(2,lambda x,y:sandwich(J*x+K*y,u[a]))
        ops=[e*caps[a]-d[a],e*caps[a+3]-u[a],
             H[a]*(m+1-c[a])-u[a],(e-H[a])*(c[a]+1)-d[a]]
        for v in (i,j):
            if v<2:ops.append(d[a]*move(v,a,2)-u[v])
        for op in ops:yield quad(3,lambda x,y,z:sandwich(B[0]*x+B[1]*y+B[2]*z,op))

    p=R(156,m*(m-1))
    yield 1,[unit*((caps[2]-p)**2*(caps[2]-edge)+p*p*edge*C(n,2)-(2*edge*p+p*p)*325)
             +times(d[2],d[2])*(edge+2*p)-sandwich(d[2],d[2])]

def value(p,x):
    y=Z(0)
    for a in reversed(p):y=y*x+a
    return y


def node(m,y):
    pos=0
    total={}
    for _,rows in blocks(m):
        for row in rows:
            a=value(y[pos],m)
            for k,x in row.items():
                if x:total[k]=total.get(k,0)+a*x
            pos+=1
    assert pos==len(y)==236
    assert len(total)==91 and not any(total.values()),(m,len(total),[k for k,v in total.items() if v][:5])
    return len(total)


def coefficients(y):
    # Extract reversed Taylor coefficients one entry at a time.
    pos=count=0
    for size,rows in blocks(1500):
        entries=y[pos:pos+len(rows)]
        pos+=len(rows)
        if not size:continue
        def degree(p):
            return max((i for i,v in enumerate(p) if v),default=-1)
        degrees=[degree(entries[(j+1)*(j+2)//2-1]) for j in range(size)]
        assert min(degrees)>=0
        D=max(degrees)
        arrays=[]
        for i in range(size):
            for j in range(i+1):
                p=entries[len(arrays)]
                offset=degrees[i]+degrees[j]
                assert not any(p) or (offset%2==0 and 2*degree(p)<=offset)
                f=[0]*(D+1)
                for k,v in enumerate(p):
                    if v:
                        l=k+D-offset//2
                        t=Z(v)
                        for h in reversed(range(l+1)):
                            f[D-h]+=C(l,h)*t
                            t*=1500
                arrays.append(f)
        for matrix in zip(*arrays,strict=True):
            test_signs(size,matrix)
            count+=1
    assert pos==len(y)
    return count



if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    with gzip.open(Path(__file__).with_name('ray67.json.gz'),'rt') as f:y=json.load(f)
    assert max(map(len,y))<=152 and len(y)==236
    assert all(type(v) is int for p in y for v in p)
    print(coefficients(y),'reversed coefficients')
    print(sum(node(m,y) for m in range(1500,1800)),'transfer coordinates')
