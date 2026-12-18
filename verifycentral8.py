"""Exact test of the central eight-particle certificates in self transfer coordinates.
Run with Python 3.10+ and assertions enabled. Standard library only.
"""
from fractions import Fraction as K
from functools import cache
from math import comb, prod
from pathlib import Path
import json


def C(n,k):
    return K(comb(n,k))


def check_edge(q,m,c,h):
    assert type(h) is int and 0<h<1000
    x=c*h/1000
    assert 1<x<c
    A=B=K(0)
    for t in range(q,0,-1):
        gamma=1-K(2*(t+1),t*(m+1-q+t))
        assert 0<gamma<1
        A,B=1+gamma*A,K(2*(q-t),t)+gamma*B
    def direction(u):return (u+1)/(2*u-1)**2
    assert B*direction(x)<x
    assert A+B*(direction(x)+direction(c))<c+x
    return x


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


def parameters(k,v,w):
    assert len(v)==3 and len(w)==4
    v=[*v,v[-1]]
    w=[w[0],w[1],w[1],w[2],w[3],w[3]]
    j=(4,k,k)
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
    return [d[0],d[1],d[3],d[4]],[checks[i] for i in (0,1,3,4)]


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


def system(k,high,caps,edge):
    r=4
    j=(r,k,k)
    b=[2*t for t in j]
    m=sum(j)
    N=2*m
    limits,ulim=caps[:2],caps[2:]

    @cache
    def W(i):
        if i==2*k:return one-sum(W(l) for l in range(0,2*k,2))
        return Row({(4,i):K(1)})
    @cache
    def T(s,t,h):
        s,t=sorted((min(s,1),min(t,1)))
        if h>min(b[s],b[t]):return Row()
        if s==t:
            h=min(h,b[s]-h)
        if s and h:
            return sum(W(l)*sum((-1)**p*comb(2*k-l,p)**2*comb(l,h-p) for p in range(h+1)) for l in range(0,2*k+1,2))
        return Row({(s,t,h):K(1)}) if h else one

    @cache
    def S(s,t,h):
        if s and t:
            return sum(W(i)*C(b[1]-i,h-i)*C(2*b[1]-h-i,b[1]-i) for i in range(0,h+1,2))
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
    E=E[:2]+[S(1,2,0)-F]

    @cache
    def H(a,h):
        s,t=[v for v in range(3) if v!=a]
        p=m-j[a]
        cap=C(p,h//2)*C(j[a]+h//2,h//2)/C(m,h//2)
        if h==2:cap=limits[a]
        d=C(2*p,h)
        v=[C(b[s],h),C(b[t],h)]
        X=S(s,t,h) if s else sum(T(s,t,i)*((-1)**i*comb(i,h)) for i in range(h,b[s]+1))
        G=[[S(t,s,h),X],[X,S(s,t,h)]]
        ft=f
        B=[[G[i][l]/ft-(F-one*ft)*(v[i]*v[l]/(d*ft)) for l in range(2)]
           for i in range(2)]
        B=[row+[one*vi] for row,vi in zip(B,v)]+[[one*vi for vi in v+[d]]]

        if h==8 and a!=0:
            B=[[G[i][l]/f for l in range(2)]+[F*(v[i]/f)] for i in range(2)]+[[F*(vi/f) for vi in v+[d]]]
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
    rows.extend(W(h) for h in range(0,2*k+1,2))
    for h in range(9,high+1):
        rows.append(sum(T(1,1,h-i)*((-1)**i*C(2*k-h+i,i)**2/C(N-2*h+i+1,i)) for i in range(h+1)))
    for s,t in [(0,1)]:
        for i in range(0,b[s]+1):
            rows.extend([w(s,t,i),Q(s,t,i)])
    for h in (2,4,6,8):
        u=4-h//2
        mult=C(u+k,u)*C(m-k,u)/C(m,u)/f
        for i in range(2):
            if i==0 and h==8:continue
            z=sum(T(1,i,v)*((-1)**v*C(b[i]-v,h-v)) for v in range(h+1))
            rows.append(z*mult-T(0,i,h))
    mu=C(2*k,2)/C(N,2)
    c=ulim[1]
    V=T(1,1,2)-one*C(2*k,2)*mu
    T3=Row({(3,2,2,2):K(1)})-T(1,1,2)*(3*mu)+one*C(2*k,2)*(2*mu**2)
    rows.append(V*(edge-mu)+one*(c-mu)**2*(c-edge)-T3)
    sizes=[1]*(len(rows)-3)

    def block(n,g):
        sizes.append(n)
        rows.extend(g(i,l)*(2 if i!=l else 1) for i in range(n) for l in range(i+1))
    block(1,lambda i,l:M(0,0,1))
    for h in range(2,9):
        block(2,lambda i,l:M(i,l,h))
    for a in range(2):
        block(1 if a==0 else 2,lambda i,l:G(a,i,l))
        jj=[0,2] if a==0 else [0,1,2]
        for h in [4,6]:block(len(jj),lambda i,l:H(a,h)[jj[i]][jj[l]])
        if a:
            block(2,lambda i,l:H(a,8)[i+1][l+1])
        else:
            block(1,lambda i,l:H(a,8)[i][l])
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
        return L3(i,l,4) if a==0 else (gram(i,l)-L3(i,l,4))/K(2)
    def D(a,i,l):return gram(i,l)+L3(i,l,a+1)-2*Z(a,i,l)
    for a in range(2):
        s,t=[h for h in range(3) if h!=a]
        q=j[a]
        def inv(i,l):
            if i<2:
                if i==l:
                    u=(s,t)[i];w=(t,s)[i]
                    g=S(w,u,2)
                else:g=S(s,t,2) if s else sum(T(s,t,h)*((-1)**h*comb(h,2)) for h in range(2,b[s]+1))
                ft=f
                return g/ft-(F-one*ft)*(C(b[(s,t)[i]],2)*C(b[(s,t)[l]],2)/C(N-b[a],2)/ft)
            if l<2:return gram(i-2,(s,t)[l]+1)
            return D(a,i-2,l-2)
        span=[0,1,2,4]
        ids=([0] if a==0 else [0,1])+[h+2 for h in span]
        block(len(ids),lambda i,l:inv(ids[i],ids[l]))
        def quad(fn):block(len(span),lambda i,l:fn(span[i],span[l]))
        quad(lambda i,l:L3(i,l,a+1))
        quad(lambda i,l:gram(i,l)*limits[a]-D(a,i,l))
        quad(lambda i,l:gram(i,l)*ulim[a]-L3(i,l,a+1))
        quad(lambda i,l:Z(a,i,l)*(m+1-q)-L3(i,l,a+1))
        quad(lambda i,l:(gram(i,l)-Z(a,i,l))*(q+1)-D(a,i,l))
        if a==1:
            c=k;w=r-1
            ratio=C(w+c,w)*C(m-c,w)/C(m,w)/f
            quad(lambda i,l:D(a,i,l)*ratio-L3(i,l,1))

    return rows,sizes


def pd(y,sizes):
    i=3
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


def check(record):
    k,high,v,w,h,y=record
    assert type(k) is int and 12<=k<=36
    assert type(high) is int and high==(36 if k==18 else 14)
    caps,checks=parameters(k,v,w)
    x=check_edge(k,4+2*k,caps[-1],h)
    rows,sizes=system(k,high,caps,x)
    assert all(type(n) is int for n in y) and len(y)==len(rows)
    pd(y,sizes)
    total={}
    for r,c in zip(rows,y,strict=True):
        for h,z in r.items():total[h]=total.get(h,0)+z*c
    assert not any(total.values())
    assert len(total)==23+k
    return len(rows),sum(sizes),len(total),checks


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    sums=[0]*3
    tests=[0]*4
    with Path(__file__).with_name('central8.jsonl').open() as f:
        for count,(k,line) in enumerate(zip(range(12,37),f,strict=True),1):
            record=json.loads(line)
            assert record[0]==k
            *stats,checks=check(record)
            sums=[x+y for x,y in zip(sums,stats,strict=True)]
            for i in checks:tests[i]+=1
    assert count==25
    print(count,'cases;',sums[0],'multipliers;',sums[1],'positive minors;',sums[2],'coordinates; caps',tests)
