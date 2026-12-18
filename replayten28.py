"""Independent replay (optional gmpy2 acceleration) in transfer weights and self purities."""
try:
    from gmpy2 import mpq as R
except ImportError:
    from fractions import Fraction as R
from functools import cache
from itertools import combinations
import gzip
from math import comb as C, prod, gcd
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


def alternate(m,edge,caps,last,delta):
    k=9
    c=(5,k,m-5-k)
    n=m*2
    b=tuple(x*2 for x in c)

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
    f=phi(*c)*(1+R(delta,100000))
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
        if h==2:
            if (x,y)==(4,10) and m>=356:return R(207,199)*phi(*parts)/f
            if (x,y) in ((4,9),(4,10),(5,8)):return phi(*parts)/f
        elif x<=3 or x+y<=13:return phi(*parts)/f

    for i in range(3):yield 0,[sum(T(i,z,1) for z in range(3))-unit*b[i]]
    for i in (0,1):yield 0,[transfer(i,2,0)-F]
    yield 1,[gap]
    yield 1,[unit]
    for i,j in combinations(range(3),2):
        for h in range(1,b[i],2):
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

    def quad(dim,g):
        def ev(*indices):
            return g(*[indices.count(i) for i in range(dim)])
        diag=[ev(i) for i in range(dim)]
        return dim,[diag[i] if i==j else ev(i,j)-diag[i]-diag[j]
                    for i in range(dim) for j in range(i+1)]

    for h in range(1,last+1):
        d=3 if h>1 else 2
        yield d,[M(i,j,h)*(1+(i!=j)) for i in range(d) for j in range(i+1)]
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

    p=R(182,m*(m-1))
    yield 1,[unit*((caps[2]-p)**2*(caps[2]-edge)+p*p*edge*C(n,2)-(2*edge*p+p*p)*378)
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


def validate(m,v,w):
    s,*eta=map(lambda t:R(t,10**9),v)
    j=[5,9,m-14]
    o=[R(q,m-q) for q in j]
    z=[R(q*(q-1),(m-q)*(m-q-1)) for q in j]
    assert R(1,2)<s<1 and (2*s-1)**2>1-8*prod(o)
    assert s*s>z[0]*z[1]
    assert s*(s*s-z[0]*z[1])>z[2]*(s*(z[0]+z[1])+2*z[0]*z[1])
    for i,q in enumerate(j):
        a=eta[i]
        p=(3*s-(2-s)*a)
        u=4*(2-s)**2
        assert a<1 and p>0 and a*u>p*p
        assert ((a*u-p*p)/(u-p*p))**2>o[i-1]*o[i-2]
        for b,h in ((q,i),(m-q,i+3)):
            n=m-b
            d=R(*w[h])
            assert 1<d<=R((b+1)*n,m)
            if d==R((b+1)*n,m):continue
            slope=((b+1)*n-m+m*a*a)/d
            # Maximize each occupation parabola on its own interval, by cases.
            x2=b*(1-d/R(b+1))
            y2=R(n,n-1)*(n-d)
            removal=(slope>=4*y2 and slope*y2<n*n)
            if 4*(b+1)**2*x2<=slope*b*b:
                creation=slope*x2<b*b
            else:
                creation=1+slope*R(b,4*(b+1))<=d
            assert removal or creation


def excess(m,cap,x):
    assert 1<x<cap
    # Expand the backward recurrence into products; check each possible count.
    factor=R(1)
    a=1
    b=R(0)
    for i in range(2,15):
        a+=factor
        b+=factor*R(28-2*i,i)
        factor*=R(i*(m-13+i)-2*i-2,i*(m-13+i))
    for s in range(2,int(378/x)+1):
        e=R(1,4)/(cap-1)+R(s-1,4)/(x-1)
        assert a+(b+R(26*(s-1),s))*e<cap+(s-1)*x

def replay(record):
    k=9
    last,m,e0,v,w,d,piv,Y,delta=record
    assert last==(8 if m<33 else 6) and 28<=m and type(delta)==int and delta>=0
    assert d>0 and all(type(t) is int for t in [m,e0,last,*Y,d,*piv])
    assert len(piv)==(79+2*last) and set(piv)<=set(range(len(Y)))
    assert all(i<j for i,j in zip(piv,piv[1:]))
    Y=[x*d for x in Y]
    for i in piv:Y[i]//=d
    if delta:
        j=(5,9,m-14)
        caps=[R(q*(m-q+1),m) for q in (*(m-x for x in j),*j)]
    else:
        validate(m,v,w)
        caps=[R(x,y) for x,y in w]
    x=R(e0,10)
    excess(m,caps[2],x)
    total=Sum()
    count=pos=0
    for dim,rows in alternate(m,x,caps,last,delta):
        cs=Y[pos:pos+len(rows)]
        assert len(cs)==len(rows)
        test_signs(dim,cs)
        for x,row in zip(cs,rows,strict=True):
            for t,v0 in row.items():total[t]=total.get(t,0)+x*v0
        pos+=len(rows)
        count+=dim
    assert pos==len(Y) and len(total)==len(piv)
    assert not any(total.values()),(m,e0,[i for i,v in total.items() if v][:4])
    return pos,count,len(total)



def cover(pairs):
    def f(n):return R(2002*C(n-9,5),C(n,5))
    points=dict(pairs)
    assert len(points)==len(pairs)==291 and list(points.items())==sorted(pairs)
    assert [m for m,e in pairs if not e]==list(range(28,316))
    assert all(e>=0 for m,e in pairs)
    value=f(315)
    for n in range(631,2*max(points)+1):
        value*=R((n-10)*(n-18),n*(n-28))
        if n%2==0:
            m=n//2
            if m in points:value=R(100000+points[m],100000)*f(m)
            assert value<R(21,20)*f(m)
    m=max(points)
    assert value*R(C(2*m,10),C(2*m-18,10))<2002*R(21,20)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    sums=[0]*3
    pairs=[]
    with gzip.open(Path(__file__).with_name('ten28.jsonl.gz'),'rt') as f:
        for line in f:
            record=json.loads(line)
            pairs.append((record[1],record[-1]))
            sums=[x+y for x,y in zip(sums,replay(record),strict=True)]
    cover(pairs)
    print(len(pairs),'identities in transfer coordinates:',sums,'last half-dimension',pairs[-1][0])
