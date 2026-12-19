"""Transfer coordinates, reversed pivots, sorted-coefficient rectangles."""
from pathlib import Path
import gzip,json
from replaycut32 import unit
from replaysame32 import R,Sum,test_signs,excess
from functools import cache
from replaytwelve28 import choose
from itertools import combinations
from math import comb as C
from fractions import Fraction as Q
from replayjointprofile32 import input_data,gram,profiles
from replayjointexcess32 import spectrum,shift,boxes
from replayjointsign32 import check

# Transfer-coordinate construction of replaycut32, with the extra test.
def alternate(r0,m,edge,caps,cost):
    last=6
    k=16-r0
    c=(r0,k,m-16)
    n=m*2
    b=tuple(x*2 for x in c)

    short=(b[0],b[1],min(b[2],32))

    @cache
    def sw(i,s):
        assert not s%2 and 0<=s<=short[i]
        if not s:return unit-sum(sw(i,u) for u in range(2,short[i]+1,2))
        return Sum({(i,s):1})

    @cache
    def z(i,h):
        t=short[i]
        return sum(sw(i,s)*sum((-1)**p*C(t-s,p)**2*C(s,h-p) for p in range(h+1))
                   for s in range(0,t+1,2))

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
            if short[i]==b[i]:return z(i,h)
            return sum(z(i,d)*C(b[i]-short[i],h-d) for d in range(h+1))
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
        if i==2:
            assert h==2 and x+y==17
            return None
        if parts[i]==1:
            assert r0==4 and h==6 and i==0
            return caps[3-i-j]/f
        assert x+y<=16
        return phi(*parts)/f

    for i in range(3):yield 0,[sum(T(i,z,1) for z in range(3))-unit*b[i]]
    for i in (0,1):yield 0,[transfer(i,2,0)-F]
    yield 1,[gap]
    yield 1,[unit]
    for i,j in combinations(range(3),2):
        for h in range(b[i]+1):
            yield 1,[W(i,j,h)]
            yield 1,[Q(i,j,h)]

    for i in range(2):
        for to in range(3):
            if to==i:continue
            for h in range(4,last+1,2):
                factor=move(i,to,h)
                if not factor:continue
                for t in range(3):
                    yield 1,[transfer(t,to,b[t]-h)*factor-T(i,t,h)]

    if r0<=7:yield 1,[unit*phi(r0,r0,m-2*r0)-transfer(0,0,0)]
    for i,t in enumerate(short):
        for s in range(0,t+1,2):yield 1,[sw(i,s)]
    for h in range(b[1]+1,short[2]+1):
        t=short[2]
        yield 1,[sum(z(2,h-s)*R((-1)**s*C(t-h+s,s)**2,C(n-2*h+s+1,s)) for s in range(h+1))]

    def quad(dim,g):
        def ev(*indices):
            return g(*[indices.count(i) for i in range(dim)])
        diag=[ev(i) for i in range(dim)]
        return dim,[diag[i] if i==j else ev(i,j)-diag[i]-diag[j]
                    for i in range(dim) for j in range(i+1)]

    for h in range(1,b[1]+1):
        ix=[i for i in range(3) if short[i]>=h and (i<2 or h>1)]
        yield len(ix),[M(i,j,h)*(1+(i!=j)) for i in ix for j in ix if i>=j]
    for a in range(3):
        yield quad(2,lambda *x:gram2(a,*x))
        for h in range(4,1+last,2):yield quad(3,lambda *v:gram(a,h,*v))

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

    def P(v):
        coeff=sum(x*R(q*(q-1),m*(m-1)) for x,q in zip(v[1:4],c,strict=True))
        coeff+=R(c[0]*v[4]+c[1]*v[5],m)
        return sum((w*x for w,x in zip([e,*u,H[0],H[1]],v,strict=True) if x),e*(-coeff))

    def sandwich(v,L):
        return sum(tr(i,j,h)*(x*y*z)
                   for i,x in v.items() if x for j,y in v.items() if y
                   for h,z in L.items() if z) or Sum()

    for a in range(3):
        i,j=sorted(set(range(3))-{a})
        def joint(x,y,*v):
            t=P(v)-e*R(x*C(c[i],2)+y*C(c[j],2),C(m-c[a],2))
            q=C(b[i],2)*x+C(b[j],2)*y
            norm=upper(i,j,2,x,y)-gap*R(q*q,C(n-b[a],2))
            return norm*R(1,f)+times(t,u[i]*x+u[j]*y)*2+sandwich(t,d[a])
        yield quad(8,joint)
        ops=[u[a],e*caps[a]-d[a],e*caps[a+3]-u[a],
             H[a]*(m+1-c[a])-u[a],(e-H[a])*(c[a]+1)-d[a]]
        for v in (i,j):
            r=move(v,a,2)
            if r:ops.append(d[a]*r-u[v])
        for op in ops:yield quad(6,lambda *v:sandwich(P(v),op))

    p=R(240,m*(m-1))
    yield 1,[unit*((caps[2]-p)**2*(caps[2]-edge)+p*p*edge*C(n,2)-(2*edge*p+p*p)*496)
             +times(d[2],d[2])*(edge+2*p)-sandwich(d[2],d[2])]
    if cost:
        a=R(33,50)
        # D - pI - a times the centered one-body lift
        V=d[2]-e*p-(H[0]+H[1]-e*R(16,m))*a
        upper=(caps[2]-p+a*cost)**2*(caps[2]-edge)
        yield 1,[unit*upper-sandwich(V,d[2]-e*edge)]


def blocks(r,m,edge,caps,cost):
    for i,pair in enumerate(alternate(r,m,edge,caps,cost)):
        if i==7 and r==8:
            yield 1,[Sum({(0,1,j):-2 for j in range(1,16,2)})]
        yield pair


def rows(r,m,e,caps,l,cost):
    yield from blocks(r,m,e,caps,cost)
    if l:
        base=-32**2
        value=unit*(base-R(512,m)-R(l,1000))
        for i in range(2,33,2):
            value+=Sum({(2,i):i-(32-i)**2-base})
        yield 1,[value]


@cache

@cache
def condition(z,h,e,t,d):
    y=Q(int(d.numerator),int(d.denominator))
    x=Q(e,100)
    g=Q(z,1000)
    assert 3<=x<y<=Q(32,3)
    shift(y,x,g,Q(t,10000))
    if not z:
        excess(45,d,R(e,100))
        return (0,0,0)
    return (*spectrum(y,x,g),profiles(y,g))


def cover(data):
    upper=0
    for i,a in enumerate(data):
        assert a[0]==upper and ((not a[1])==(i==0))
        assert a[3]>=0 and (i==0 or a[3]<upper)
        upper=a[3]
    assert upper==0 and len(data)==27


def replay(record):
    r,m=8,45
    z,h,e,l,t,v,w,d,piv,Y=record
    assert d>0 and all(type(q) is int for q in (z,h,e,l,t,*v,d,*piv,*Y))
    assert min(h,z,l)>=0 and t>0 and len(w)==6 and v==[29,45,223,1000]
    assert len(piv)==116 and set(piv)<=set(range(len(Y))) and min(piv)==3 and 4 in piv
    assert all(i<j for i,j in zip(piv,piv[1:]))
    Y=[x*d for x in Y]
    for i in piv:Y[i]//=d
    caps=[R(a,b) for a,b in w]
    for i,k in enumerate((8,8,29,37,37,16)):
        n=m-k
        tt=R(223,1000) if i%3==2 else R(29,m)
        cap=caps[i]
        assert 1<cap<R((k+1)*n,m)
        S=((k+1)*n-m+m*tt*tt)/cap
        J=k*(1-cap/(k+1))
        L=R(n,n-1)*(n-cap)
        left=(S*k*k>=4*(k+1)**2*J and J*S<k*k)
        right=(S>=4*L and L*S<n*n)
        assert left or right or 1+S*R(k,4*(k+1))<=cap
    if h:caps[2]=R(21600-h,2025)
    cost=R(t,10000)
    tests=condition(z,h,e,t,caps[2])
    edge=R(e,100)
    total=Sum()
    count=pos=nb=0
    for dim,rr in rows(r,m,edge,caps,l,cost):
        cs=Y[pos:pos+len(rr)]
        assert len(cs)==len(rr)
        test_signs(dim,cs)
        for x,row in zip(cs,rr,strict=True):
            for t,v0 in row.items():total[t]=total.get(t,0)+x*v0
        pos+=len(rr)
        count+=dim
        nb+=bool(dim)
    assert pos==len(Y) and len(total)==len(piv)
    assert not any(total.values())
    return pos,nb,count,len(total),*tests


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    with gzip.open(Path(__file__).with_name('joint90.jsonl.gz'),'rt') as f:
        data=[json.loads(s) for s in f]
    cover(data)
    check()
    print('boxes',boxes())
    line,mix=input_data()
    print('nested',len(line),len(mix),*map(sum,zip(*map(gram,mix))))
    stats=[]
    for rec in data:
        stats.append(replay(rec))
        print(*rec[:5],*stats[-1])
    print('transfer totals',len(data),[sum(a) for a in zip(*stats)])
