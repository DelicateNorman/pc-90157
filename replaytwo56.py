"""Independent transfer comparison for 6,11,11."""
from functools import cache
from itertools import combinations,groupby
from math import comb as C,prod,isqrt
from pathlib import Path
from fractions import Fraction as Q
import gzip,json
from replaytwelve28 import R,choose,Sum,unit,test_signs

def alternate(edge,caps,sq):
    last=6
    r0,k,m=6,11,28
    c=(r0,k,m-17)
    n=m*2
    b=tuple(x*2 for x in c)

    short=b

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
        if x+y==17 and x>r0:return None
        if i==2:
            assert h==2
            return None
        assert x+y<=16
        return phi(*parts)/f

    for i in range(3):yield 0,[sum(T(i,z,1) for z in range(3))-unit*b[i]]
    for i in (0,1):yield 0,[transfer(i,2,0)-F]
    yield 1,[gap]
    yield 1,[unit]
    yield 1,[T(1,2,22)-unit]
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

    p=R(272,m*(m-1))
    if edge:
        yield 1,[unit*((caps[2]-p)**2*(caps[2]-edge)+p*p*edge*C(n,2)-(2*edge*p+p*p)*561)
                 +times(d[2],d[2])*(edge+2*p)-sandwich(d[2],d[2])]


    if sq:yield 1,[times(d[2],d[2])-unit*(561*p+sq)]

def validate(w):
    assert len(w)==6
    for i,q in enumerate([6,11,11]):
        a=R(17,25) if not i else R(38,125)
        m=28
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




def read(row):
    x,s,w,den,indices,mults=row
    assert (x,s) in ((0,8200),(250,0))
    assert den>0 and all(type(v) is int for v in [x,s,den,*indices,*mults])
    assert indices==sorted(set(indices)) and indices[0]>=0 and indices[-1]<len(mults)
    assert len(indices)==110 and len(mults)==787
    validate(w)
    d=[R(*p)for p in w]
    y=[v*den for v in mults]
    for i in indices:y[i]//=den
    count=pos=blocks=0
    total=Sum()
    for dim,rows in alternate(R(x,100),d,R(s,100)):
        cs=y[pos:pos+len(rows)]
        test_signs(dim,cs)
        for multiplier,r in zip(cs,rows,strict=True):
            for i,z in r.items():total[i]=total.get(i,0)+multiplier*z
        pos+=len(rows);blocks+=dim>0;count+=dim
    assert pos==len(y) and len(total)==len(indices)
    assert not any(total.values())
    return pos,blocks,count,len(total)
def source():
    with gzip.open(Path(__file__).with_name('two56.jsonl.gz'))as f:
        a,b=map(json.loads,f)
    assert a[:2]==[0,8200] and b[:2]==[250,0]
    return [a,b]
def comparison(w,K=Q(38,125),S=Q(82)):
    # Endpoint and middle control values of the quadratic on each cell.
    P=K*K
    def ratios(i):
        b=Q(C(11,i),C(17,i))
        return b,b*C(6,i)/C(22,i)
    p,a=ratios(1)
    q,b=ratios(2)
    assert 3*P/(1-P)>a>b and P+p*(1-P)<Q(680,1000)
    def value(t):
        v=q-(q+p)*t
        u=b+(a-b)*t
        return (1-u)*(1-v)*P-u*(1+v)
    def part(l,h):
        x,y=value(l),value(h)
        assert min(x,y)>0
        u=(l+h)/2
        if 4*value(u)>x+y:return 1
        assert h-l>Q(1,4096)
        return part(l,u)+part(u,h)
    pieces=part(Q(0),Q(1))
    p=Q(C(17,2),C(28,2));d=Q(*w[2])
    assert p*C(56,2)<561 and 1<Q(5,2)<d and (d-p)**2<S<2*(d-p)**2
    H=Q(33,14)
    B=Q(11,9)-Q(2,7)
    # sqrt(H B) < 3/2. Expand the remaining quadratic in T-(d+5/2).
    assert Q(9,4)>B*H
    def gap(s):
        t=d+Q(5,2)+s
        u=t-Q(3,7)
        W=t/34+3*u/22-Q(11,14)
        assert min(u,W)>0
        return (t*t/17+u*u/11-t+Q(51,196)-(t+u)/14-B/8-3*W/2)
    x,y,z=map(gap,(0,1,2))
    h=(x+z)/2-y
    assert h==Q(28,187) and min(x,y-x-h)>0
    return pieces
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    for v in source():print('transfer',v[:2],read(v),comparison(v[2]))
