"""Raw traces for the simultaneous bounds at degree 30. Run without -O."""
from fractions import Fraction as K
from functools import cache
from math import comb, prod
from pathlib import Path
import gzip
import json
from verifytwelve28 import C, Row, one, cap, pd


F=K
from math import comb as choose, isqrt
from mean48 import boxes

def direction(tau,x):
    a=F(1,3)
    return (a+tau*x)/(a+(x-a)**2/(1-a)+tau*x*x/a)


def partial(ks,eta,P,d,l):
    m=sum(ks); n=m-d
    assert len(l)==10 and all(type(v) is int for v in l)
    charges=[F(v,10**7) for v in l]
    b=charges[:3];t=charges[3]
    z=charges[4:7];w=charges[7:]
    assert min(z+w)>=0
    count=0
    for i,k in enumerate(ks):
        for j in range(min(2*d,2*k)+1):
            q=F(2*k-j,2)
            top=q*(n+1-q)/n
            bound=b[i]+j*t
            if j%2:
                assert top-F(1,2)-F(1,4*n)<=bound
            else:
                assert top-1<=bound
                cost=sum(z) if j in (0,2*d) else z[i] if j==2 else 0
                if j in (0,2,2*d):cost+=w[i]
                assert top<=bound+cost*F(choose(n,int(q)),choose(m,k))
            count+=1
    return F(n,3)*(sum(b)+2*d*t+P*sum(z)+sum(v*v*h for h,v in zip(w,eta))),count


def up(x):
    assert x>=0
    return F(1+isqrt((x*10**16).numerator//(x*10**16).denominator),10**8)


def head(ks,eta,P,H,tau,lp):
    m=sum(ks)
    assert len(lp)==7
    R=up(H*direction(tau,H))
    v=[i*R for i in range(m+1)]
    checks=0
    for d,l in enumerate(lp):
        s,a=partial(ks,eta,P,d,l)
        v[m-d]=min(v[m-d],up(s))
        checks+=a
    for i in range(m-1,0,-1):v[i]=min(v[i],v[i+1])
    hull=[]
    for i,y in enumerate(v):
        while len(hull)>1:
            a,b=hull[-2:]
            if (v[b]-v[a])*(i-b)>=(y-v[b])*(b-a):break
            hull.pop()
        hull.append(i)
    rates=[]
    for a,b in zip(hull,hull[1:]):rates.extend([(v[b]-v[a])/(b-a)]*(b-a))
    assert len(rates)==m and min(rates)>=0 and rates==sorted(rates,reverse=True)
    assert all(sum(rates[:i])>=v[i] for i in range(m+1))
    margin=H-sum(t*t for t in rates)
    assert margin>0,(ks,float(margin))
    return checks,margin

def line(m,k,e,ys):
    def coef(t):
        v=1-F(2*t+2,t*(m+1-k+t))
        assert v>0
        return v
    def upper(p):
        b=[F(0)]*(k+2)
        for t in range(p//2,0,-1):
            b[t]=1+coef(t)*b[t+1]+(p-2*t)*e/t
        return b
    assert len(ys)==4
    a,b=upper(2*k)[5],0
    low=upper(2*k-1)
    for t in (4,3,2,1):
        y=F(ys[t-1],10**6)
        p=2*y-1-coef(t)*a
        assert p>0
        a,b=y*y/p,(prod(low[1:t+1])/t+coef(t)*b)/p
    return a,b

def monotone(tau,x):
    # Increasing powers of t-x in the denominator and derivative numerators.
    c=F(3,2)+3*tau
    q=[F(1,2)-x+c*x*x,2*c*x-1,c]
    n=[tau*c*x*x+2*c*x/3-F(1,3)-tau/2,2*tau*c*x+2*c/3,tau*c]
    w=[(tau+c/3)*x*x-tau*x-F(1,6),2*(tau+c/3)*x-tau,tau+c/3]
    second=[0]*4
    for i,a in enumerate(n):
        for j,b in enumerate(q):
            if i+j:second[i+j-1]+=(2*j-i)*a*b
    assert min(q+n+w+second)>0


def mean(r,m,v,hu,p,lp,lines):
    assert 5<=r<=7 and 28<=m<=30
    ks=(r,15-r,m-15)
    s,*eta=[(t+999999)//1000000 for t in v]
    P=F(p,100)
    n=boxes(ks,s,eta,P)
    H=F(hu,10000);x=F(49,20)
    tau=1-F(2,m-r+1)
    assert F(4,5)<tau<1 and H>x
    monotone(tau,x)
    cnt,margin=head(ks,[F(t,1000) for t in eta],P,H,tau,lp)
    tail=[]
    for u,ys in zip(range(2,31),lines,strict=True):
        d=H if u<30 else x
        e=direction(tau,d)+(u-1)*direction(tau,x)
        a,b=zip(*(line(m,k,e,y) for k,y in zip(ks,ys,strict=True)))
        gap=d+(u-1)*x-(sum(a)+2*u*max(b))/3
        assert gap>0
        tail.append(gap)
    return n,cnt,margin,min(tail)


def parameters(r,k,l,v,w):
    j=(r,k,l)
    m=sum(j)
    assert len(v)==4 and all(type(x) is int for x in v)
    s,*etas=[K(x,10**9) for x in v]
    o=[K(q,m-q) for q in j]
    p=[C(q,2)/C(m-q,2) for q in j]
    assert K(1,2)<s<1 and s*s-s+2*prod(o)>0
    assert s*s>p[0]*p[1] and s**3>s*sum(p[i]*p[i-1] for i in range(3))+2*prod(p)
    y=3*s/(2-s)
    for i,e in enumerate(etas):
        z=(y-e)**2
        assert 0<e<min(1,y) and z<4*e and (4*e-z)**2>o[i-1]*o[i-2]*(4-z)**2
    assert len(w)==6 and all(type(h) is int and h>0 for pair in w for h in pair)
    d=[K(x,y) for x,y in w]
    checks=[cap(m,q,e,h) for q,e,h in zip((*j,*(m-x for x in j)),etas*2,d,strict=True)]
    return d,checks


def spectral(m,x,c):
    assert 1<x<c<=K(15*(m-14),m)
    A=B=K(0)
    for t in range(15,1,-1):
        beta=1-K(2*(t+1),t*(m-14+t))
        assert 0<beta<1
        A=1+beta*A
        B=K(2*(15-t),t)+beta*B
    a=1/(4*(c-1))
    b=1/(4*(x-1))
    U=B+28
    # s*(c+(s-1)*x-1-A)-(U*s-28)*(a+(s-1)*b), s=2+y
    assert x>U*b
    assert c+3*x-1-A>U*(a+3*b)-28*b
    assert 2*(c+x-1-A)>(2*U-28)*(a+b)


def system(r,m,edge,caps,hu):
    Hmax=6
    k=15-r
    l=m-15
    j=(r,k,l)
    b=[2*t for t in j]
    m=sum(j)
    N=2*m
    limits,ulim=caps[:3],caps[3:]

    deg=min(30,b[2])
    def owntrace(t):
        i=min(t,deg-t)
        return Row({(2,2,i):K(1)}) if i else one

    @cache
    def T(s,t,h):
        s,t=sorted((s,t))
        if h>min(b[s],b[t]):return Row()
        if s==t==2:
            return sum(owntrace(i)*C(N-60,h-i) for i in range(h+1)) if m>30 else owntrace(h)
        if s==t:h=min(h,b[s]-h)
        return Row({(s,t,h):K(1)}) if h else one

    @cache
    def S(s,t,h):
        return sum(T(s,t,i)*((-1)**i*C(b[t]-i,h)) for i in range(b[min(s,t)]+1))

    @cache
    def w(s,t,h):
        a,d=b[s],b[t]
        return (S(s,t,h)-sum(w(s,t,i)*(C(d-i,h-i)*C(a+d-h-i,a-i))
                              for i in range(h)))/C(a+d-2*h,a-h)

    @cache
    def Q(s,t,h):
        return T(s,t,h)-sum(Q(s,t,i)*(comb(i,h)**2/C(N-b[s]-b[t]+2*i,i-h))
                            for i in range(h+1,b[s]+1))

    @cache
    def M(s,t,h):
        return T(s,t,h)-sum(M(s,t,i)*(C(b[s]-i,h-i)*C(b[t]-i,h-i)/C(N-2*i,h-i))
                            for i in range(h))

    F=S(0,1,0)
    f=comb(r+k,r)*C(m-k,r)/C(m,r)
    E=[sum(T(s,t,1) for t in range(3))-one*b[s] for s in range(3)]
    E.extend([S(0,2,0)-F,S(1,2,0)-F])

    @cache
    def H(a,h):
        s,t=[v for v in range(3) if v!=a]
        p=m-j[a]
        cap=C(p,h//2)*C(j[a]+h//2,h//2)/C(m,h//2)
        if h==2:cap=limits[a]
        d=C(2*p,h)
        v=[C(b[s],h),C(b[t],h)]
        X=sum(T(s,t,i)*((-1)**i*comb(i,h)) for i in range(h,b[s]+1))
        G=[[S(t,s,h),X],[X,S(s,t,h)]]
        B=[[G[i][l]/f-(F-one*f)*(v[i]*v[l]/(d*f)) for l in range(2)]
           for i in range(2)]
        B=[row+[one*vi] for row,vi in zip(B,v)]+[[one*vi for vi in v+[d]]]

        def hole(y,q):
            return sum(T(y,a,i)*((-1)**i*C(b[y]-i,q-i)) for i in range(q+1))
        z=sum(hole(a,i)*((-1)**i*C(2*p-i,h-i)) for i in range(h+1))
        P=[[T(s,s,h),T(s,t,h),hole(s,h)],[T(t,s,h),T(t,t,h),hole(t,h)],
           [hole(s,h),hole(t,h),z]]
        return [[B[i][l]-P[i][l]/cap for l in range(3)] for i in range(3)]

    def G(a,i=0,l=0):
        D=H(a,2)
        c=[C(j[t],2)/C(m-j[a],2) for t in range(3) if t!=a]
        return D[i][l]-D[2][l]*c[i]-D[i][2]*c[l]+D[2][2]*(c[i]*c[l])

    rows=E+[F-one*f,one]
    for s,t in [(0,1),(0,2),(1,2)]:
        for i in range(b[s]+1):
            rows.extend([w(s,t,i),Q(s,t,i)])
    for s,t in [(0,1),(0,2),(1,0),(1,2)]:
        for h in range(4,Hmax+1,2):
            moved=j[s]-h//2
            a=3-s-t
            ratio=C(moved+j[a],moved)*C(m-j[a],moved)/C(m,moved)/f
            if moved==1:ratio=limits[a]/f
            for i in range(3):
                hole=sum(T(t,i,u)*((-1)**u*C(b[i]-u,h-u)) for u in range(h+1))
                rows.append(hole*ratio-T(s,i,h))
    rows.append(one*(C(2*r,r)*C(m-r,r)/C(m,r))-S(0,0,0))
    for i in (0,1):
        for h in range(0,b[i]+1,2):rows.append(w(i,i,h))

    @cache
    def own(h):
        return (sum(owntrace(i)*((-1)**i*C(deg-i,h)) for i in range(deg+1))
                -sum(own(i)*(C(deg-i,h-i)*C(2*deg-h-i,deg-i)) for i in range(h)))/C(2*deg-2*h,deg-h)

    @cache
    def proj(h):
        return owntrace(h)-sum(proj(i)*(C(deg-i,h-i)**2/C(N-2*i,h-i)) for i in range(h))

    for h in range(0,deg+1,2):rows.append(own(h))
    for h in range(b[1]+1,deg+1):rows.append(proj(h))
    sizes=[1]*(len(rows)-5)

    def block(n,g):
        sizes.append(n)
        rows.extend(g(i,l)*(2 if i!=l else 1) for i in range(n) for l in range(i+1))
    block(2,lambda i,l:M(i,l,1))
    for h in range(2,b[0]+1):block(3,lambda i,l:M(i,l,h))
    for h in range(b[0]+1,b[1]+1):block(2,lambda i,l:M(i+1,l+1,h))
    for a in range(3):
        block(2,lambda i,l:G(a,i,l))
        for h in range(4,1+Hmax,2):block(3,lambda i,l:H(a,h)[i][l])
    @cache
    def gram(i,l):
        i,l=sorted((i,l))
        if i==0:
            if l==0:return one*C(N,2)
            if l<=3:return one*C(b[l-1],2)
            return one*(N-1)*b[l-4]/K(2)
        if l<=3:return T(i-1,l-1,2)
        if i<=3:return T(i-1,l-4,1)*(b[i-1]-1)/K(2)
        return (T(i-4,l-4,1)*(N-2)+one*b[i-4]*b[l-4])/K(4)
    @cache
    def L3(i,l,t):
        i,l,t=sorted((i,l,t))
        return gram(l,t) if i==0 else Row({(3,i,l,t):K(1)})
    def Z(a,i,l):
        return L3(i,l,a+4) if a<2 else gram(i,l)-L3(i,l,4)-L3(i,l,5)
    def D(a,i,l):return gram(i,l)+L3(i,l,a+1)-2*Z(a,i,l)
    for a in range(3):
        s,t=[h for h in range(3) if h!=a]
        q=j[a]
        def inv(i,l):
            if i<2:
                if i==l:
                    u=(s,t)[i];w=(t,s)[i]
                    g=S(w,u,2)
                else:g=sum(T(s,t,h)*((-1)**h*comb(h,2)) for h in range(2,b[s]+1))
                return g/f-(F-one*f)*(C(b[(s,t)[i]],2)*C(b[(s,t)[l]],2)/C(N-b[a],2)/f)
            if l<2:return gram(i-2,(s,t)[l]+1)
            return D(a,i-2,l-2)
        def lift(fn,V):
            @cache
            def tab(i,l):return fn(max(i,l),min(i,l))
            def g(i,l):return sum(tab(s,t)*(u*v) for s,u in V[i].items() for t,v in V[l].items())
            block(len(V),g)
        cols=[Row({i:K(1)}) for i in range(6)]
        for i in [1,2,3]:
            cols[i]=cols[i]-cols[0]*(C(j[i-1],2)/C(m,2))
        for i in [4,5]:cols[i]=cols[i]-cols[0]*K(j[i-4],m)
        V=[Row({i:K(1),2:-C(j[u],2)/C(m-q,2)}) for i,u in enumerate((s,t))]
        V+=[Row({u+2:t0 for u,t0 in col.items()}) for col in cols]
        lift(inv,V)
        def sub(fn):lift(fn,cols)

        sub(lambda i,l:L3(i,l,a+1))
        sub(lambda i,l:gram(i,l)*limits[a]-D(a,i,l))
        sub(lambda i,l:gram(i,l)*ulim[a]-L3(i,l,a+1))
        sub(lambda i,l:Z(a,i,l)*(m+1-q)-L3(i,l,a+1))
        sub(lambda i,l:(gram(i,l)-Z(a,i,l))*(q+1)-D(a,i,l))
        for u in (s,t):
            if u<2:
                ratio=K(j[u]*(m-j[u]+1),(q+1)*(m-q))
                sub(lambda i,l:D(a,i,l)*ratio-L3(i,l,u+1))

    c=limits[2]
    p=C(15,2)/C(m,2)
    spectral(m,edge,c)
    z={0:-1-p,3:K(1),4:K(2),5:K(2)}
    row=sum((gram(i,l)*edge-D(2,i,l))*(x*y) for i,x in z.items() for l,y in z.items())
    block(1,lambda i,l:row+one*((c-p)**2*(c-edge)))
    if hu:
        cap0=K(hu,10000)
        mid=sum(C(t,2) for t in j)/(3*C(m,2))
        x=K(49,20)
        def ave(i,l):
            return sum(L3(i,l,k) for k in (1,2,3))/3
        block(6,lambda i,l:gram(i,l)*cap0-ave(i,l))
        a=[-mid,K(1,3),K(1,3),K(1,3)]
        row=sum((gram(i,l)*x-ave(i,l))*(a[i]*a[l]) for i in range(4) for l in range(4))
        block(1,lambda i,l:row+one*((cap0-mid)**2*(cap0-x)))
    return rows,sizes



def points():
    return [(r,m) for m in (28,29,30,48,49,50,51) for r in range(5 if m<48 else 4,8)]


def check(rec):
    r,m,e,v,w,hu,p,lp,lines,d,piv,Y=rec
    assert (r,m) in points()
    assert all(type(t) is int for t in [r,m,e,hu,p,d,*piv,*Y]) and d>0
    assert piv==sorted(set(piv)) and 0<=min(piv) and max(piv)<len(Y)
    y=[x if i in piv else x*d for i,x in enumerate(Y)]
    caps,_=parameters(r,15-r,m-15,v,w)
    if m<48:
        assert 0<p<300 and len(lines)==29 and all(type(x) is int for g in lines for line in g for x in line)
        stats=mean(r,m,v,hu,p,lp,lines)
    else:
        assert hu==p==0 and lp==lines==[]
        stats=(0,0,K(1),K(1))
    rows,sizes=system(r,m,K(e,10),caps,hu)
    pd(y,sizes)
    val={}
    for a,c in zip(rows,y,strict=True):
        for i,t in a.items():val[i]=val.get(i,0)+t*c
    assert not any(val.values()),(r,m,[t for t,v in val.items() if v][:4])
    assert len(val)==len(piv)
    return len(rows),sum(sizes),len(val),*stats


def records():
    with gzip.open(Path(__file__).with_name('edges30.jsonl.gz'),'rt') as f:
        return [json.loads(s) for s in f]


def cover(data):
    assert [tuple(t[:2]) for t in data]==points()


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    data=records()
    cover(data)
    stats=[check(rec) for rec in data]
    print('records',len(data),'multipliers, signs, cancellations, boxes, sector tests',
          [sum(a) for a in list(zip(*stats))[:5]])
    print('minimum margins, floors times 10^6:',
          [min(a)*10**6//1 for a in list(zip(*stats))[5:]])
