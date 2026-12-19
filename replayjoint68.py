"""Independent transfer-coordinate, inverse-weight and clipped-polytope verification."""
from functools import cache
from itertools import combinations,groupby
from math import comb as C,prod,isqrt
from pathlib import Path
from fractions import Fraction as Q
import gzip,json
from replayslice68 import signs,phases
from replayprefix68 import cap as profile

from replaytwelve28 import R,choose,Sum,unit,test_signs
signs=cache(signs)
def alternate(r0,m,edge,caps,shift,low,alpha,sq):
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
        if x+y==16 and x>r0:return None
        if i==2:
            assert h==2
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
    if edge:
        yield 1,[unit*((caps[2]-p)**2*(caps[2]-edge)+p*p*edge*C(n,2)-(2*edge*p+p*p)*496)
                 +times(d[2],d[2])*(edge+2*p)-sandwich(d[2],d[2])]


        j=H[0]+H[1]-e*R(16,m)
        v=d[2]-e*p-j*alpha
        charge=(caps[2]-p+shift*alpha)**2*(caps[2]-edge)
        yield 1,[unit*charge-sandwich(v,d[2]-e*edge)]
    if sq:yield 1,[times(d[2],d[2])-unit*(496*p+sq)]
    if low:
        # Use the smaller side of the last split.
        t=short[2]
        yield 1,[z(2,1)-unit*(R(t*t,n)+low)]


def validate(r0,m,v,w):
    s,*eta=map(lambda t:R(t,10**9),v)
    j=[r0,16-r0,m-16]
    o=[R(q,m-q) for q in j]
    z=[R(q*(q-1),(m-q)*(m-q-1)) for q in j]
    assert R(1,2)<s<1 and (2*s-1)**2>1-8*prod(o)
    assert s*s>z[0]*z[1]
    assert s*(s*s-z[0]*z[1])>z[2]*(s*(z[0]+z[1])+2*z[0]*z[1])
    for i,q in enumerate(j):
        a=eta[i]
        p=(3*s-(2-s)*a)
        u=4*(2-s)**2
        if i==2:assert signs(m,r0,s,a)
        else:
            assert 0<a<1 and p>0 and a*u>p*p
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




def read(t):
    m,z,a,h,x,price,lo,v,w,den,indices,mults=t
    co=90
    assert m in (33,34) and v[-1]==(320000000 if m==33 else 307700000)
    assert den>0 and all(type(u) is int for u in [den,*indices,*mults,*v,*t[:7]])
    assert indices==sorted(set(indices)) and indices[0]>=0 and indices[-1]<len(mults) and len(indices)==114
    y=[s*den for s in mults]
    for j in indices:y[j]//=den
    validate(7,m,v,w)
    d=[R(x,y) for x,y in w]
    if h:d[2]=R(16*m*(m-15)-h,m*m)
    count=pos=blocks=0
    total=Sum()
    for dim,rows in alternate(7,m,R(x,100),d,R(price,10000),R(a,1000),R(co,100),R(lo,100)):
        cs=y[pos:pos+len(rows)]
        test_signs(dim,cs)
        for multiplier,row in zip(cs,rows,strict=True):
            for i,z in row.items():total[i]=total.get(i,0)+multiplier*z
        pos+=len(rows);blocks+=dim>0;count+=dim
    assert pos==len(y) and len(total)==len(indices)
    assert not any(total.values())
    return pos,blocks,count,len(total)


def ceilroot(u):
    assert u>=0
    return Q(isqrt(int(u*2**100))+1,2**50)

def boundary(m,g,d,x):
    v=Q(3,5)
    mu=Q(16,m);b=1-2*mu
    c=Q(m-16,4*(m-15))
    def check(l,r):
        # Boundary segment, both T and U decrease with y.
        low=x+(d-r)*Q(9,5);hi=x+(d-l)*Q(9,5)
        T=r+v*low
        U=T+(1+v)*b
        u=l+v*hi+(1+v)*b
        a=c/(l-1);f=c/(low-1)
        assert f>=a>=Q(1,m)
        base1=2*(a-Q(1,m));base2=2*(f-a)
        def radius(s,t):
            return ceilroot(g*(base1*(s+t)**2+base2*t*t))
        W=2*u/(m-16);coef=(4*mu-1)/2
        assert 2*U/(m-16)>coef>0
        L=radius(W-coef,v*(W-v*coef))
        L+=(a+v*f)*ceilroot(2*g*(a*(1+2*v)+f*v*v))
        slope=2*v*(T/16+U/(m-16))
        assert slope>v*v+2*v*a+2*v*radius(1,v)/(m-16)
        P=c*(2*(1+v+v*v)+(2+b)*(1/(l-1)+v*v/(low-1))+2*v*(hi+1+b)/(l-1))
        margin=T*T/16+U*U/(m-16)-r-v*v*low-(1+v*v)*mu*b-P-L
        if margin>0:return 1
        assert r-l>Q(1,2**21)
        a=(2*l+r)/3;t=(l+2*r)/3
        return check(l,a)+check(a,t)+check(t,r)
    return check((5*x+9*d)/14,d)

def control(m,z,l,h,xc,t,s):
    d=Q(16*m*(m-15)-h,m*m)
    p=Q(240,m*(m-1))
    g,x=Q(z,1000),Q(xc,100)
    cap=4*m-42
    assert cap in (90,94)
    assert s==0 and t>0 and 1<x<d-Q(1,10)
    a=Q(9,10)
    assert (m-1)*a<=62
    assert (d-p)**2>cap*Q(9,14)
    B=(d-p+a*Q(t,10000))**2
    assert B<cap
    def need(y):return ((y-p)**2+a*a*g/(8*(x-1))-B)/(2*a*(y-p))
    y0=d-Q(1,10)
    for y in (x,y0):assert need(y)<=y/(m-15)-Q(16,m)
    assert need(d)<0 and 2*need(d)**2>=g*(Q(m-16,4*(m-15))/(y0-1)-Q(1,m))
    return boundary(m,g,d,x)

def source():
    with gzip.open(Path(__file__).with_name('joint68.jsonl.gz')) as f:
        return [json.loads(s) for s in f]

def check(data,run=True):
    assert list(map(len,data))==[12]*27
    counts=[]
    for m,band in [(33,data[:10]),(34,data[10:])]:
        assert all(t[0]==m and all(type(a) is int for a in t[:7]) and 0<t[3]<1000 for t in band)
        assert band[0][1:3]==[18000,800] and not any(band[0][4:7])
        assert band[1][1:3]==[800,0] and band[1][4:7]==[0,0,(4*m-42)*100]
        end=0
        for t in reversed(band[2:]):
            assert t[2]==end<t[1] and t[4]>100 and t[6]==0
            end=t[1]
        assert end==800
        if not run:continue
        phases(m)
        vs,ns=zip(*(profile(m,t[1],t[3]) for t in band))
        segments=[control(*t[:7]) for t in band[2:]]
        print('clip and boundary',m,sum(vs),sum(ns),sum(segments))
        counts.extend(read(t) for t in band)
    if run:return [sum(c) for c in zip(*counts,strict=True)]

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print('transfer',check(source()))
