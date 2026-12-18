"""Exact test of the (7,7,m-14) certificates in raw trace coordinates.
Run with Python 3.10+ and assertions enabled. Standard library only.
"""
from fractions import Fraction as K
from functools import cache
from math import comb, prod
from pathlib import Path
import json
import gzip


def C(n,k):
    return K(comb(n,k)) if n>=0 else K((-1)**k*comb(k-n-1,k))


def cap(m,q,eta,d):
    n=m-q
    D=K((q+1)*n,m)
    assert 1<d<=D
    if d==D:return 0
    Z=m*(D-1+eta**2)
    L=Z/d
    if 4*(q+1)*d*(d-1)>=q*Z:return 1
    J=q*(1-d/(q+1))
    if 4*(q+1)**2*J<=q*q*L and L*J<q*q:return 2
    J=n*(n-d)/(n-1)
    assert n>1 and 4*J<=L and L*J<n*n
    return 3


def parameters(k,l,v,w):
    j=(7,k,l)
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


class Row(dict):
    def __add__(self,y):
        if y==0:
            return self
        z=Row(self)
        for k,a in y.items():
            z[k]=z.get(k,0)+a
        return z
    __radd__=__add__

    def __mul__(self,c):
        return Row((k,c*v) for k,v in self.items())
    __rmul__=__mul__

    def __sub__(self,y):
        return self+y*(-1)

    def __truediv__(self,c):
        return self*(K(1)/c)


one=Row({():K(1)})


def spectral(m,x,c):
    assert 1<x<c<=K(14*(m-13),m)
    A=B=K(0)
    for t in range(14,1,-1):
        beta=1-K(2*(t+1),t*(m-13+t))
        assert 0<beta<1
        A=1+beta*A
        B=K(2*(14-t),t)+beta*B
    a=1/(4*(c-1))
    b=1/(4*(x-1))
    U=B+26
    # s*(c+(s-1)*x-1-A)-(U*s-26)*(a+(s-1)*b), s=2+y
    assert x>U*b
    assert c+3*x-1-A>U*(a+3*b)-26*b
    assert 2*(c+x-1-A)>(2*U-26)*(a+b)


def system(m,edge,caps,Hmax):
    k=7
    l=m-7-k
    r=7
    j=(7,k,l)
    b=[2*t for t in j]
    m=sum(j)
    N=2*m
    limits,ulim=caps[:3],caps[3:]

    @cache
    def T(s,t,h):
        s,t=sorted(0 if i==1 else i for i in (s,t))
        if h>min(b[s],b[t]):return Row()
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
    E=[sum(T(s,t,1) for t in range(3))-one*b[s] for s in (0,2)]
    E.extend([S(0,2,0)-F,Q(0,2,13)])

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
    for i in range(1,14,2):rows.append(Q(0,0,i))
    for i in range(1,14,2):
        rows.append(w(0,2,i))
        if i<13:rows.append(Q(0,2,i))
    for i in range(0,15,2):rows.extend([w(0,2,i),Q(0,2,i),w(0,0,i)])

    @cache
    def Tstar(h):
        h=min(h,28-h)
        return sum(T(2,2,i)*C(56-N,h-i) for i in range(h+1))

    @cache
    def Wstar(h):
        z=sum(Tstar(i)*((-1)**i*C(28-i,h)) for i in range(29))
        return (z-sum(Wstar(i)*(C(28-i,h-i)*C(56-h-i,28-i)) for i in range(h)))/C(56-2*h,28-h)

    @cache
    def Mstar(h):
        return Tstar(h)-sum(Mstar(i)*(C(28-i,h-i)**2/C(N-2*i,h-i)) for i in range(h))

    rows.extend(Wstar(i) for i in range(0,29,2))
    rows.extend(Mstar(i) for i in range(15,29))
    for s,t in [(0,1),(0,2)]:
        for h in range(4,Hmax+1,2):
            moved=j[s]-h//2
            a=3-s-t
            ratio=C(moved+j[a],moved)*C(m-j[a],moved)/C(m,moved)/f
            for i in (0,2):
                hole=sum(T(t,i,u)*((-1)**u*C(b[i]-u,h-u)) for u in range(h+1))
                rows.append(hole*ratio-T(s,i,h))
    sizes=[1]*(len(rows)-4)

    def block(n,g):
        sizes.append(n)
        rows.extend(g(i,l)*(2 if i!=l else 1) for i in range(n) for l in range(i+1))
    block(1,lambda i,l:M(0,0,1))
    for h in range(2,15):block(2,lambda i,l:M(2*i,2*l,h))
    for a in (1,2):
        block(2 if a==1 else 1,lambda i,l:G(a,i,l))
        for h in (4,6):
            if a==1:block(3,lambda i,l:H(a,h)[i][l])
            else:block(2,lambda i,l:H(a,h)[2*i][2*l])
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
        i,l,t=sorted({2:1,5:4}.get(x,x) for x in (i,l,t))
        return gram(l,t) if i==0 else Row({(3,i,l,t):K(1)})
    def Z(a,i,l):
        return L3(i,l,a+4) if a<2 else gram(i,l)-L3(i,l,4)-L3(i,l,5)
    def D(a,i,l):return gram(i,l)+L3(i,l,a+1)-2*Z(a,i,l)
    for a in (1,2):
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
        cols=[cols[i] for i in (0,1,3,4)]
        V=[Row({i:K(1),2:-C(j[u],2)/C(m-q,2)}) for i,u in enumerate((s,t))]
        if a==2:V=V[:1]
        V+=[Row({u+2:t0 for u,t0 in col.items()}) for col in cols]
        lift(inv,V)
        def sub(fn):lift(fn,cols)

        sub(lambda i,l:L3(i,l,a+1))
        sub(lambda i,l:gram(i,l)*limits[a]-D(a,i,l))
        sub(lambda i,l:gram(i,l)*ulim[a]-L3(i,l,a+1))
        sub(lambda i,l:Z(a,i,l)*(m+1-q)-L3(i,l,a+1))
        sub(lambda i,l:(gram(i,l)-Z(a,i,l))*(q+1)-D(a,i,l))
        for u in (s,t):
            if u==0:
                ratio=K(j[u]*(m-j[u]+1),(q+1)*(m-q))
                sub(lambda i,l:D(a,i,l)*ratio-L3(i,l,u+1))

    c=limits[2]
    p=C(14,2)/C(m,2)
    spectral(m,edge,c)
    z={0:-1-p,3:K(1),4:K(2),5:K(2)}
    row=sum((gram(i,l)*edge-D(2,i,l))*(x*y) for i,x in z.items() for l,y in z.items())
    block(1,lambda i,l:row+one*((c-p)**2*(c-edge)))
    return rows,sizes


def pd(y,sizes):
    i=4
    for n in sizes:
        if n==1:assert y[i]>0
        else:
            a=[[y[i+max(j,k)*(max(j,k)+1)//2+min(j,k)] for k in range(n)] for j in range(n)]
            s=1
            for k in range(n):
                assert a[k][k]>0
                for p in range(k+1,n):
                    for q in range(k+1,n):
                        a[p][q],rem=divmod(a[p][q]*a[k][k]-a[p][k]*a[k][q],s)
                        assert rem==0
                s=a[k][k]
        i+=n*(n+1)//2
    assert i==len(y)


def decode(rec):
    m,e,v,w,d,piv,y=rec
    assert all(type(t) is int for t in [m,e,d,*piv,*y])
    assert 28<=m<=176 and 40<=e<=50 and d>0
    assert len(y)==306
    assert 4<=len(piv)<=50
    assert piv==sorted(set(piv)) and 0<=min(piv) and max(piv)<len(y)
    active=set(piv)
    return [x if i in active else x*d for i,x in enumerate(y)]


def check(rec):
    y=decode(rec)
    m,e,v,w=rec[:4]
    caps,checks=parameters(7,m-14,v,w)
    rows,sizes=system(m,K(e,10),caps,6)
    pd(y,sizes)
    total={}
    for row,c in zip(rows,y,strict=True):
        for key,z in row.items():total[key]=total.get(key,0)+z*c
    assert len(total)==46 and not any(total.values())
    return len(rows),sum(sizes),len(total),checks


def coverage(points):
    assert points==list(range(28,177))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    tests=[0]*4
    points=[]
    totals=[0]*3
    with gzip.open(Path(__file__).with_name('diag28.jsonl.gz'),'rt') as f:
        for line in f:
            r=json.loads(line)
            points.append(r[0])
            *values,checks=check(r)
            for h in checks:tests[h]+=1
            totals=[a+b for a,b in zip(totals,values,strict=True)]
    coverage(points)
    print(len(points),'records, multipliers, minors, cancellations',totals,'cap counts',tests)
