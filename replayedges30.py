"""Transfer and complementary-cubic replay of the joint 30-fermion comparison."""
from functools import cache
from itertools import combinations
from math import comb as C, prod
from pathlib import Path
import gzip
import json
from replaytwelve28 import R, choose, Sum, unit, test_signs


def excess(m,cap,x):
    assert 1<x<cap
    # Expand the backward recurrence into products; check each possible count.
    factor=R(1)
    a=1
    b=R(0)
    for i in range(2,16):
        a+=factor
        b+=factor*R(30-2*i,i)
        factor*=R(i*(m-14+i)-2*i-2,i*(m-14+i))
    for s in range(2,int(435/x)+1):
        e=R(1,4)/(cap-1)+R(s-1,4)/(x-1)
        assert a+(b+R(28*(s-1),s))*e<cap+(s-1)*x

def alternate(r0,m,edge,caps,hu):
    last=6
    k=15-r0
    c=(r0,k,m-15)
    n=m*2
    b=tuple(x*2 for x in c)

    short=(b[0],b[1],min(b[2],30))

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
            assert h==2 and x+y==16
            return None
        if parts[i]==1:
            assert r0==4 and h==6 and i==0
            return caps[3-i-j]/f
        assert x+y<=15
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

    yield 1,[unit*phi(r0,r0,m-2*r0)-transfer(0,0,0)]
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

    p=R(210,m*(m-1))
    yield 1,[unit*((caps[2]-p)**2*(caps[2]-edge)+p*p*edge*C(n,2)-(2*edge*p+p*p)*435)
             +times(d[2],d[2])*(edge+2*p)-sandwich(d[2],d[2])]


    if hu:
        av=sum(u)*R(1,3)
        upper=R(hu,10000)
        def raw(*v):
            t=sum(w*x for w,x in zip([e,*u,H[0],H[1]],v,strict=True))
            return sandwich(t,e*upper-av)
        yield quad(6,raw)
        x=R(49,20)
        mu=sum(R(q*(q-1),3*m*(m-1)) for q in c)
        yield 1,[sandwich(av-e*mu,e*x-av)+unit*((upper-mu)**2*(upper-x))]


def validate(r0,m,v,w):
    s,*eta=map(lambda t:R(t,10**9),v)
    j=[r0,15-r0,m-15]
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


def replay(record):
    r,m,e,v,w,hu,p,lp,lines,d,piv,Y=record
    assert r in (4,5,6,7) and 44<=e<=55
    assert m in (28,29,30,48,49,50,51)
    if m<=30:
        assert r>=5 and len(lp)==7 and len(lines)==29
        stats=scalar(record)
    else:
        assert hu==p==0 and not lp and not lines
        stats=(0,R(1),R(1))
    assert (hu>0)==(m<=30)
    assert d>0 and all(type(t) is int for t in [m,r,e,hu,*Y,d,*piv])
    assert len(piv)==[104,106,108,110][r-4]+min(m-30,0) and set(piv)<=set(range(len(Y)))
    assert all(i<j for i,j in zip(piv,piv[1:]))
    Y=[x*d for x in Y]
    for i in piv:Y[i]//=d
    validate(r,m,v,w)
    caps=[R(x,y) for x,y in w]
    edge=R(e,10)
    excess(m,caps[2],edge)
    total=Sum()
    count=pos=0
    for dim,rows in alternate(r,m,edge,caps,hu):
        cs=Y[pos:pos+len(rows)]
        assert len(cs)==len(rows)
        test_signs(dim,cs)
        for x,row in zip(cs,rows,strict=True):
            for t,v0 in row.items():total[t]=total.get(t,0)+x*v0
        pos+=len(rows)
        count+=dim
    assert pos==len(Y) and len(total)==len(piv)
    assert not any(total.values()),(r,m,e,[i for i,v in total.items() if v][:4])
    return pos,count,len(total),*stats


def overlap(ks,w,P):
    m=sum(ks)
    s,*q=[R(x,10**9) for x in w]
    u=3*s/(2-s)
    assert all(y<u for y in q)
    # Bisect the longest edge, using unrounded caps.
    stack=[([R(0)]*3,q)];leaves=0
    while stack:
        a,b=stack.pop()
        if sum(x*x for x in b)>P:
            low=[];high=[2*prod(b)]
            for k in range(3):
                i,j=k-2,k-1
                L=R(ks[i]*ks[j],(m-ks[i])*(m-ks[j]))
                low.append(a[k]**2+min(0,(a[i]*a[j])**2-L*(1-a[i]**2)*(1-a[j]**2)))
                h=(u-a[k])**2-a[i]**2-a[j]**2
                high.append(h*(b[k] if h>=0 else a[k]))
            if max(low)<=min(high):
                j=max(range(3),key=lambda i:b[i]-a[i])
                t=(b[j]+a[j])/2
                assert b[j]-a[j]>R(1,10**15)
                l,h=a.copy(),b.copy()
                l[j]=h[j]=t
                stack.extend([(l,b),(a,h)])
                continue
        leaves+=1
    return leaves


def active(ks,v,H,P,lp):
    from math import isqrt
    m=sum(ks)
    eta=[R(t,10**9) for t in v[1:]]
    tau=1-R(2,m+1-min(ks))
    def up(t):return R(isqrt(int(t*10**20))+1,10**10)
    cap=up(H*(R(1,3)+tau*H)/(R(1,2)-H+(R(3,2)+3*tau)*H*H))
    S=[j*cap for j in range(m+1)]
    for d,row in enumerate(lp):
        n=m-d
        a,b,c,u,*z=[R(x,10**7) for x in row]
        assert min(z)>=0
        for i,k in enumerate(ks):
            for w in range(min(2*k,2*d)+1):
                for degree in range(w%2,min(2*k-w,2*n-2*k+w)+1,2):
                    j=(2*k-w-degree)//2
                    gain=R(j*(n-degree+1-j),n)
                    price=[a,b,c][i]+u*w
                    if not degree:
                        for p in range(3):
                            if w in {0,2*d} or (w==2 and p==i):
                                price+=z[p]*R(C(n,j),C(m,k))
                        if w in {0,2*d,2}:price+=z[3+i]*R(C(n,j),C(m,k))
                    assert gain<=price
        S[n]=min(S[n],up((a+b+c+2*d*u+sum(z[:3])*P+
                     sum(p*t*t for p,t in zip(z[3:],eta)))*n/3))
    j=0;cost=0
    while j<m:
        t,i=max(((S[i]-S[j])/(i-j),i) for i in range(j+1,m+1))
        cost+=(i-j)*max(0,t)**2
        if t<=0:break
        j=i
    assert cost<H,(m,float(cost-H))
    return H-cost


def tail(ks,H,lines):
    m=sum(ks)
    tau=1-R(2,m+1-min(ks))
    G=lambda u:(R(1,3)+tau*u)/(R(1,2)-u+(R(3,2)+3*tau)*u*u)
    x=R(49,20)
    slacks=[]
    for s in range(2,31):
        d=x if s==30 else H
        e=G(d)+(s-1)*G(x)
        A=[];B=[]
        for k,ys in zip(ks,lines[s-2],strict=True):
            def cf(i):
                t=i*(m+1-k+i)
                return R(t-2*i-2,t)
            def upper(deg,i):
                return sum(prod(cf(y) for y in range(i,t))*(1+(deg-2*t)*e/t)
                           for t in range(i,1+deg//2))
            # Combine the four linear inequalities in forward order.
            weights=[]
            for i in range(1,5):
                y=R(ys[i-1],10**6)
                # Record the data here; eliminate the bidiagonal terms by
                # a determinant recurrence below.
                weights.append((y,cf(i),prod(upper(2*k-1,j) for j in range(1,i+1))/i))
            D=[R(0)]*6
            D[5]=R(1)
            for i in (4,3,2,1):
                y,c,_=weights[i-1]
                n=upper(2*k,5) if i==4 else weights[i][0]**2*D[i+2]
                D[i]=(2*y-1)*D[i+1]-c*n
                assert D[i]>0
            A.append(weights[0][0]**2*D[2]/D[1])
            B.append(sum(weights[i][2]*D[i+2]*prod(t[1] for t in weights[:i]) for i in range(4))/D[1])
        slacks.append(3*(d+(s-1)*x)-sum(A)-2*s*max(B))
    assert min(slacks)>0
    return min(slacks)/3

def scalar(rec):
    r,m,b,v,w,h,p,l,y,*_=rec
    ks=(r,15-r,m-15);H=R(h,10000);P=R(p,100)
    return overlap(ks,v,P),active(ks,v,H,P,l),tail(ks,H,y)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    with gzip.open(Path(__file__).with_name('edges30.jsonl.gz'),'rt') as f:
        data=list(map(json.loads,f))
    expected={(r,m) for r in range(4,8) for m in range(28,52)
              if m>=48 or (r>4 and m<=30)}
    assert set(tuple(rec[:2]) for rec in data)==expected and len(data)==len(expected)
    stats=list(zip(*(replay(rec) for rec in data)))
    print(len(data),'transfer records; multipliers, signs, coordinates, phase boxes',
          [sum(a) for a in stats[:4]])
    print('minimum margins, floors times 10^6:',[int(min(a)*10**6) for a in stats[4:]])
