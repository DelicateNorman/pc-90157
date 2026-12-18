"""Independent replay in transfer weights and self purities."""
try:
    from gmpy2 import mpq as R
except ImportError:
    from fractions import Fraction as R
from functools import cache
import gzip
from math import comb as C, gcd, factorial
from pathlib import Path
import json


def choose(n,h):
    return C(n,h) if n>=0 else (-1)**h*C(h-1-n,h)


class Sum(dict):
    def __add__(self,x):
        w=Sum(self)
        if x:
            for i,c in x.items():w[i]=w.get(i,0)+c
        return w
    __radd__=__add__

    def __mul__(self,x):
        return Sum((i,c*x) for i,c in self.items())
    __rmul__=__mul__

    def __sub__(self,x):return self+x*(-1)


unit=Sum({():1})


def alternate(m,edge):
    r,k=6,6
    halves=(6,6,m-12)
    caps=[R(q*(m-q+1),m) for q in (*(m-p for p in halves),*halves)]
    n=2*m
    c=(r,k,m-r-k)
    b=tuple(2*i for i in c)



    @cache
    def W(i,j,s):
        i,j=0,2
        assert 0<=s<=12
        if s==0:return unit-sum(W(i,j,t) for t in range(1,b[i]+1))
        return Sum({(i,j,s):1})

    @cache
    def T(i,j,h):
        i,j=sorted((i,j))
        if i==1:i=0
        if j==1:j=0
        if i==j:
            t=min(h,b[i]-h)
            return Sum({(i,t):1}) if t else unit
        return sum(W(i,j,s)*sum((-1)**t*C(b[i]-s,t)*C(b[j]-s,t)*C(s,h-t)
                               for t in range(h+1)) for s in range(b[i]+1))

    def transfer(i,j,h,cross=False):
        # Remove h from i; cross uses both removals.
        a,d=b[i],b[j]
        if i==j or max(i,j)<2:
            return sum(T(i,j,s)*((-1)**s*C(s if cross else a-s,h)) for s in range(a+1))
        return sum(W(i,j,s)*(C(a-s,h-s)*C(a+d-s-h,a-s if cross else d-s)
                              *((-1)**s if cross else 1)) for s in range(min(d,h)+1))

    def Q(i,j,h):
        return sum(T(i,j,s)*R((-1)**(s-h)*C(s,h)**2,C(n-b[i]-b[j]+s+h+1,s-h))
                   for s in range(h,b[i]+1))

    @cache
    def M(i,j,h):
        return sum(T(i,j,h-s)*R((-1)**s*C(b[i]-h+s,s)*C(b[j]-h+s,s),
                               C(n-2*h+s+1,s)) for s in range(h+1))

    def compression(i,j,h):
        def q(v):return C(c[v],h//2)*C(m-c[v],h//2)
        return sum(M(a,z,h)*R(x*y,q(0)**2)
                   for a,x in ((0,-q(i)),(i,q(0))) for z,y in ((0,-q(j)),(j,q(0))))

    f=R(C(r+k,k)*C(m-r,k),C(m,k))
    F=transfer(1,0,0)
    gap=F-unit*f

    def gram(a,h,x,y,z):
        i,j=sorted(set(range(3))-{a})
        p=m-c[a]
        upper=transfer(i,j,h)*(x*x)+transfer(j,i,h)*(y*y)+transfer(i,j,h,True)*(2*x*y)
        d=C(2*p,h)
        q=x*C(b[i],h)+y*C(b[j],h)
        # Project off W first; add back the parallel component.
        upper=(upper-F*R(q*q,d))*R(1,f)+unit*R((q+z*d)**2,d)
        def hole(v):
            return sum(T(v,a,s)*((-1)**s*C(b[v]-s,b[v]-h)) for s in range(h+1))
        purity=sum(T(a,a,s)*choose(n-2*b[a],h-s) for s in range(h+1))
        lower=T(i,i,h)*(x*x)+T(j,j,h)*(y*y)+T(i,j,h)*(2*x*y)
        lower+=hole(i)*(2*z*x)+hole(j)*(2*z*y)+purity*(z*z)
        cap=R(C(p,h//2)*C(c[a]+h//2,h//2),C(m,h//2))
        return upper-lower*R(1,cap)

    def gram2(a,x,y):
        i,j=sorted(set(range(3))-{a})
        z=-R(x*c[i]*(c[i]-1)+y*c[j]*(c[j]-1),(m-c[a])*(m-c[a]-1))
        return gram(a,2,x,y,z)

    def gram4(a):
        i,j=sorted(set(range(3))-{a})
        def vec(q):
            return [R(C(m-q+t,t)*C(m-4+t,q-4+t),C(m,q)) if q+t>=4 else R(0)
                    for t in (0,1)]
        A,B,Z=map(vec,(c[i],c[j],m-c[a]))
        def det(v,w):return v[0]*w[1]-v[1]*w[0]
        return gram(a,4,1,det(Z,A)/det(B,Z),det(A,B)/det(B,Z))

    def occ(a):return sum(T(a,i,1) for i in range(3))-unit*b[a]

    yield 0,[occ(0)]
    yield 0,[occ(2)]
    yield 0,[transfer(0,2,0)-F]
    yield 1,[gap]
    for t in range(1,12,2):yield 1,[Q(0,0,t)]
    for t in range(1,12,2):
        yield 1,[W(0,2,t)]
        yield 1,[Q(0,2,t)]

    def quad(dim,g):
        def ev(*indices):
            return g(*[indices.count(i) for i in range(dim)])
        diag=[ev(i) for i in range(dim)]
        return dim,[diag[i] if i==j else ev(i,j)-diag[i]-diag[j]
                    for i in range(dim) for j in range(i+1)]

    yield 1,[M(0,0,1)]
    yield 1,[compression(2,2,2)]
    yield 2,[M(0,0,3),M(0,2,3)*2,M(2,2,3)]
    yield 1,[compression(2,2,4)]
    yield quad(2,lambda *v:gram2(0,*v))
    yield 1,[gram4(0)]
    yield 1,[gram2(2,1,0)]

    # Cubics in I, the two U's and D_0.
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
    e,u0,u1,d0=[Sum({i:1}) for i in (0,1,3,4)]
    u=[u0,u0,u1]
    h=(e+u0-d0)*R(1,2)
    H=[h,h,e-2*h]
    d=[d0,d0,4*h-e+u1]

    def sandwich(v,L):
        return sum(tr(i,j,h)*(x*y*z)
                   for i,x in v.items() if x for j,y in v.items() if y
                   for h,z in L.items() if z) or Sum()

    p=R(132,m*(m-1))
    C0=u0-e*R(30,m*(m-1))
    C2=d[2]-e*p
    Z=h-e*R(6,m)
    g=[R(q*(m-q),m-1) for q in c]
    J=C2-C0*(g[2]/g[0])
    for a in (0,2):
        i,j=sorted(set(range(3))-{a})
        def joint(x,y,z,w):
            v=R(C(6,2)*x+C(c[j],2)*y,C(m-c[a],2))
            t=J*z+Z*w-e*v-C0*((x*g[i]+y*g[j]-g[a]*v)/(caps[a]*g[0]))
            q=C(b[i],2)*x+C(b[j],2)*y
            norm=transfer(i,j,2)*(x*x)+transfer(j,i,2)*(y*y)+transfer(i,j,2,True)*(2*x*y)-gap*R(q*q,C(n-b[a],2))
            return norm*R(1,f)+times(t,u[i]*x+u[j]*y)*2+sandwich(t,d[a])
        if not a:yield quad(4,joint)
        else:yield quad(3,lambda x,z,w:joint(x,0,z,w))
        yield quad(2,lambda x,y:sandwich(J*x+Z*y,u[a]))
        # Compare with (5,7,m-12) and (5,6,m-11).
        k0=6 if a else 7
        ratio=R(C(k0+5,5)*C(m-k0,5),C(m,5))/f
        ops=[e*caps[a]-d[a],e*caps[a+3]-u[a],
             H[a]*(m+1-c[a])-u[a],(e-H[a])*(c[a]+1)-d[a],d[a]*ratio-u0]
        for op in ops:yield quad(3,lambda x,y,z:sandwich(C0*x+C2*y+Z*z,op))
    yield 1,[unit*((caps[2]-p)**2*(caps[2]-edge)+p*p*edge*C(n,2)-(2*edge*p+p*p)*276)
             +times(d[2],d[2])*(edge+2*p)-sandwich(d[2],d[2])]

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




def value(p,x):
    v=0
    for a in reversed(p):v=v*x+a
    return v


def replay(m,edge,weights):
    pos=0
    total={}
    for dim,rows in alternate(m,edge):
        block=weights[pos:pos+len(rows)]
        for row,y in zip(rows,block,strict=True):
            for k,x in row.items():total[k]=total.get(k,0)+x*y
        pos+=len(rows)
    assert pos==len(weights) and len(total)==33
    assert not any(total.values()),(m,[i for i,v in total.items() if v][:4])
    return len(total)


def signs(a,b,edge,y):
    def translate(p,D):
        # Taylor shift, followed by conversion to Bernstein coefficients
        # with a positive binomial multiplier.
        f=[0]*(D+1)
        for z in reversed(p):
            f=[z+a*f[0]]+[c*(b-a)+a*v for c,v in zip(f,f[1:])]
        return [sum(f[j]*C(D-j,i-j) for j in range(i+1)) for i in range(D+1)]
    p=count=0
    for d,rows in alternate(a,edge):
        vec=y[p:p+len(rows)]
        p+=len(rows)
        if d:
            D=max(map(len,vec))-1
            assert D>=0
            for block in zip(*(translate(v,D) for v in vec),strict=True):
                test_signs(d,block)
                count+=1
    assert p==len(y)
    return count


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    with gzip.open(Path(__file__).with_name('middle66.json.gz'),'rt') as f:data=json.load(f)
    low=28
    count=zero=0
    for a,b,y in data:
        assert a==low and a<b and len(y)==116 and max(map(len,y))<=76
        low=b
        x=R(43 if a==28 else 41,10)
        count+=signs(a,b,x,y)
        for m in range(a,a+136):
            zero+=replay(m,x,[value(p,m) for p in y])
        print(a,b,zero,count)
    assert low==30000
    assert R(C(2*low,12),C(2*low-12,12))*R(C(low-6,6),C(low,6))<R(100121,100000)
