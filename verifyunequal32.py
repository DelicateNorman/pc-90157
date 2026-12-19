"""Raw traces for the simultaneous bounds at degree 32. Run without -O."""
from fractions import Fraction as K
from functools import cache
from math import comb, prod
from pathlib import Path
import gzip
import json
from shortsign32 import overlap
from shortbound32 import bound,counts
from shortpower32 import verify
from verifytwelve28 import C, Row, one, cap, pd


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
    overlap(m,r,s,etas[2])
    for i,e in enumerate(etas[:2]):
        z=(y-e)**2
        assert 0<e<min(1,y) and z<4*e and (4*e-z)**2>o[i-1]*o[i-2]*(4-z)**2
    assert len(w)==6 and all(type(h) is int and h>0 for pair in w for h in pair)
    d=[K(x,y) for x,y in w]
    checks=[cap(m,q,e,h) for q,e,h in zip((*j,*(m-x for x in j)),etas*2,d,strict=True)]
    return d,checks


def spectral(m,x,c):
    assert 1<x<c<=K(16*(m-15),m)
    A=B=K(0)
    for t in range(16,1,-1):
        beta=1-K(2*(t+1),t*(m-15+t))
        assert 0<beta<1
        A=1+beta*A
        B=K(2*(16-t),t)+beta*B
    a=1/(4*(c-1))
    b=1/(4*(x-1))
    U=B+30
    # s*(c+(s-1)*x-1-A)-(U*s-30)*(a+(s-1)*b), s=2+y
    assert x>U*b
    assert c+3*x-1-A>U*(a+3*b)-30*b
    assert 2*(c+x-1-A)>(2*U-30)*(a+b)


def system(r,m,edge,caps,fee,lower):
    Hmax=6
    k=16-r
    l=m-16
    j=(r,k,l)
    b=[2*t for t in j]
    m=sum(j)
    N=2*m
    limits,ulim=caps[:3],caps[3:]

    deg=min(32,b[2])
    def owntrace(t):
        i=min(t,deg-t)
        return Row({(2,2,i):K(1)}) if i else one

    @cache
    def T(s,t,h):
        s,t=sorted((s,t))
        if h>min(b[s],b[t]):return Row()
        if s==t==2:
            return sum(owntrace(i)*C(N-64,h-i) for i in range(h+1)) if m>32 else owntrace(h)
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
            if (s,t)==(1,0) and r<7:continue
            moved=j[s]-h//2
            a=3-s-t
            ratio=C(moved+j[a],moved)*C(m-j[a],moved)/C(m,moved)/f
            if moved==1:ratio=limits[a]/f
            for i in range(3):
                hole=sum(T(t,i,u)*((-1)**u*C(b[i]-u,h-u)) for u in range(h+1))
                rows.append(hole*ratio-T(s,i,h))
    if r<8:rows.append(one*(C(2*r,r)*C(m-r,r)/C(m,r))-S(0,0,0))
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
            if u<2 and (u,a)!=(1,0):
                ratio=K(j[u]*(m-j[u]+1),(q+1)*(m-q))
                sub(lambda i,l:D(a,i,l)*ratio-L3(i,l,u+1))

    c=limits[2]
    p=K(240,m*(m-1))
    for a in (K(0),K(33,50)):
        z={0:-1-p+a*K(16,m),3:K(1),4:2-a,5:2-a}
        row=sum((gram(i,l)*edge-D(2,i,l))*(x*y) for i,x in z.items() for l,y in z.items())
        block(1,lambda i,j:row+one*((c-p+a*fee)**2*(c-edge)))
    if lower:block(1,lambda i,j1:T(2,2,1)-one*(K(2*(m-16)**2,m)+lower))
    return rows,sizes


def records():
    with gzip.open(Path(__file__).with_name('unequal32.jsonl.gz'),'rt') as f:
        return [json.loads(line) for line in f]


def cover(data):
    names=[]
    for r,L,U in ((5,28,32),(6,28,41),(7,41,45)):
        for m in range(L,U+1):
            seq=('P' if m>30 else 'PQ') if r==5 else 'PQ' if r==6 else 'PQRS' if m==41 else 'PQR'
            names.extend([r,m,b] for b in seq)
    assert [d[:3] for d in data]==names
    upper=[]
    for i,row in enumerate(data):
        a=row[5]
        assert type(a) is int and a>=0
        if row[2]=='P':upper.append(None)
        else:
            assert data[i-1][5]>a
            upper.append(K(data[i-1][5],1000))
        if i==len(data)-1 or data[i+1][2]=='P':assert a==0
    return upper


@cache
def reduced(m,r,h,eta,g):
    assert (r==6 and m<=36) or r==7
    assert g is not None
    d=16-K(240*m+h,m*m)
    return d,bound(m,d,g,eta)


def check(rec,g):
    r,m,b,h,e,a,t,v,w,d,piv,Y=rec
    assert r in (5,6,7) and 28<=m<=45
    assert all(type(z) is int for z in (r,m,h,e,a,t,d,*piv,*Y)) and d>0 and min(a,h,t)>=0
    assert (b=='P')==(g is None)
    assert piv==sorted(set(piv)) and 0<=min(piv) and max(piv)<len(Y)
    caps,_=parameters(r,16-r,m-16,v,w)
    profile=tests=0
    if h:caps[2],profile=reduced(m,r,h,K(v[3],10**9),g)
    z=caps[2]
    x=K(e,10)
    assert 1<x<z<=K(16*(m-15),m)
    if g is None:spectral(m,x,z)
    else:tests=counts(m,z,x,g)

    fee=K(t,10000)
    p=K(240,m*(m-1))
    u=K(max(16,m-16),m)**2
    if g is not None:u=min(u,g/(8*(x-1)))
    c=K(33,50)
    assert z>x>p and c<m-15
    assert (z-p)**2+2*c*(z-p)*(K(16,m)-z/(m-15))+c*c*u<=(z-p+c*fee)**2
    y=[v if i in piv else d*v for i,v in enumerate(Y)]
    rows,sizes=system(r,m,x,caps,fee,K(a,1000))
    assert len(y)==len(rows)
    pd(y,sizes)
    val={}
    for row,c in zip(rows,y,strict=True):
        for i,z in row.items():val[i]=val.get(i,0)+z*c
    assert len(val)==len(piv) and not any(val.values())
    return len(rows),len(sizes),sum(sizes),len(val),tests,profile


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    data=records()
    upper=cover(data)
    verify()
    stats=[]
    for row,g in zip(data,upper,strict=True):
        item=check(row,g)
        print(*row[:3],*item)
        stats.append(item[:-1])
    print('records and totals',len(data),list(map(sum,zip(*stats))))
