"""Exact polynomial check for 30 fermions, raw traces of the three slots.
Python 3.10+, python-flint. Keep verifymiddle66.py beside this script.
"""
import gzip
import json
from functools import cache
from math import comb
from pathlib import Path
from verifymiddle66 import K, P, R, m, C, Row, one, positive


def system(r,ordinary=False,*,joint=False):
    k=15-r
    N=2*m
    j=(r,k,m-15)
    limits=[K((q+1)*(m-q),m) for q in j]
    ulim=[K(q*(m-q+1),m) for q in j]
    if not ordinary:limits[2]-=K(330,m**2)
    b=[2*t for t in j]

    @cache
    def T(s,t,h):
        s,t=sorted((s,t))
        if s!=2 and h>b[s]:return Row()
        if s==t and s!=2:h=min(h,b[s]-h)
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

    def J(s,t,h):
        gain=[C(v,h//2)*C(m-v,h//2) for v in j]
        x,y=gain[s]/gain[0],gain[t]/gain[0]
        return M(s,t,h)-M(0,t,h)*x-M(s,0,h)*y+M(0,0,h)*(x*y)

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
        ft=f
        B=[[G[i][l]/ft-(F-one*ft)*(v[i]*v[l]/(d*ft)) for l in range(2)]
           for i in range(2)]
        B=[row+[one*vi] for row,vi in zip(B,v)]+[[one*vi for vi in v+[d]]]

        if h>4:return [[B[0][0]-T(s,s,h)/cap]]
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

    def L(a):
        s,t=[j[v] for v in range(3) if v!=a]
        v=[K(1),-C(s,3)*t/(s*C(t,3)),C(s,3)*(t-s)/(s*C(s+t,3))]
        D=H(a,4)
        return sum(D[i][l]*(v[i]*v[l]) for i in range(3) for l in range(3))

    rows=E+[F-one*f]
    for s,t in [(0,1),(0,2),(1,2)]:
        for i in range(1,b[s],2):
            rows.extend([w(s,t,i),Q(s,t,i)])
    rows.append(one)
    for s in range(2):
        for h in range(4,b[s],2):
            if min(h,b[s]-h)>2*r:continue
            for i in range(2):
                if h>b[i]:continue
                move=C(j[s],h//2)*C(m-j[s]+h//2,h//2)/(C(j[2]+h//2,h//2)*C(15,h//2))
                rhs=sum(T(2,i,q)*((-1)**q*C(b[i]-q,h-q)) for q in range(h+1))
                rows.append(rhs*move-T(s,i,h))
    sizes=[1]*(len(rows)-5)

    def block(n,g):
        sizes.append(n)
        rows.extend(g(i,l)*(2 if i!=l else 1) for i in range(n) for l in range(i+1))
    block(2,lambda i,l:M(i,l,1))
    for h in range(2,2*r+1):
        if h>=5:
            if h%2:block(2,lambda i,l:M(i,l,h))
            else:block(1,lambda i,l:J(1,1,h))
        elif h%2:block(3,lambda i,l:M(i,l,h))
        else:block(2,lambda i,l:J(i+1,l+1,h))
    for a in range(3):
        if a<2:
            for h in range(4,b[1-a],2):
                if min(h,b[1-a]-h)<=2*r:block(1,lambda i,l:H(a,h)[0][0])
        block(2,lambda i,l:G(a,i,l))
        block(1,lambda i,l:L(a))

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
        a,h,p=sorted((i,l,t))
        return gram(h,p) if not a else Row({(3,a,h,p):K(1)})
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
                ft=f
                return g/ft-(F-one*ft)*(C(b[(s,t)[i]],2)*C(b[(s,t)[l]],2)/C(N-b[a],2)/ft)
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
        cols[3]=cols[3]+2*cols[4]+2*cols[5]
        gain=[K(q*(m-q),m-1) for q in j]
        thin=[cols[t]-cols[1]*(gain[t-1]/gain[0]) for t in (2,3)]
        V=[]
        for i,u in enumerate((s,t)):
            c0=C(j[u],2)/C(m-q,2)
            alpha=(gain[u]-c0*gain[a])/(limits[a]*gain[0])
            rot=Row({i:K(1),2:-c0})
            V.append(rot-Row({h+2:x*alpha for h,x in cols[1].items()}))
        V+=[Row({u+2:t0 for u,t0 in col.items()}) for col in thin]
        lift(inv,V)
        def sub(fn):lift(fn,cols[1:4])

        lift(lambda i,l:L3(i,l,a+1),thin)
        sub(lambda i,l:gram(i,l)*limits[a]-D(a,i,l))
        sub(lambda i,l:gram(i,l)*ulim[a]-L3(i,l,a+1))
        sub(lambda i,l:Z(a,i,l)*(m+1-q)-L3(i,l,a+1))
        sub(lambda i,l:(gram(i,l)-Z(a,i,l))*(q+1)-D(a,i,l))

        for u in (s,t):
            # The reverse move needs a maximum over cuts unless it just swaps them.
            if u==0 or (u==1 and (a==2 or r==7 or joint)):
                ratio=K(j[u]*(m-j[u]+1),(q+1)*(m-q))
                sub(lambda i,l:D(a,i,l)*ratio-L3(i,l,u+1))

    cap=limits[2]
    edge=K(49,10)
    z=cols[3]
    row=sum((gram(i,l)*edge-D(2,i,l))*(x*y) for i,x in z.items() for l,y in z.items())
    block(1,lambda i,l:row+one*((cap-K(210,m*(m-1)))**2*(cap-edge)))
    return rows,sizes


def strict(q):
    def ok(p):
        z=p(P([121,1]))
        assert z[0]>0 and all(x>=0 for x in z.coeffs())
    ok(q.a)
    ok(q.b)


def scalar(cut):
    j=(cut,15-cut,m-15)
    s=1-K(11,2*m)
    a=1-K(14,m)
    o=[K(q,m-q) for q in j]
    p=[C(q,2)/C(m-q,2) for q in j]
    y=3*s/(2-s)
    t=(y-a)**2
    tests=[s-K(1,2),1-s,s*s-s+2*o[0]*o[1]*o[2],s*s-p[0]*p[1],
           s**3-s*sum(p[i]*p[i-1] for i in range(3))-2*p[0]*p[1]*p[2],
           a,1-a,y-a,4*a-t,4-t,(4*a-t)**2-o[0]*o[1]*(4-t)**2]
    c=K(15*(m-14),m)
    d=c-K(330,m*m)
    L=m*(c-1+a*a)/d
    J=15*(15-d)/14
    tests.extend([d-K(49,10),c-d,J,L-4*J,225-L*J])
    A=B=K(0)
    for i in range(15,1,-1):
        r=1-K(2*(i+1),i*(m-14+i))
        tests.extend([r,1-r])
        A,B=1+r*A,K(2*(15-i),i)+r*B
    x=K(49,10)
    u=K(1,4*(d-1))
    v=K(1,4*(x-1))
    tests.extend([x-(B+28)*v,
                  d+3*x-1-A-(B+28)*(u+3*v)+28*v,
                  2*(d+x-1-A)-(2*B+28)*(u+v)])
    for v in tests:strict(v)
    return len(tests)


def clear(rows):
    den=P([1])
    for row in rows:
        for v in row.values():den=den//den.gcd(v.b)*v.b
    strict(R(den))
    return [{k:v.a*(den//v.b) for k,v in row.items()} for row in rows]




def identity(r,rows,polys):
    size,degree,n=cases[r]
    assert len(polys)==len(rows)==size and max(p.degree() for p in polys)<=degree
    totals={}
    for row,poly in zip(rows,polys,strict=True):
        for k,v in row.items():totals[k]=totals.get(k,P())+poly*v
    assert len(totals)==n and not any(totals.values()),[k for k,v in totals.items() if v]
    return len(totals)


def signs(polys,sizes,lo=121,hi=500):
    start=5
    count=0
    for n in sizes:
        end=start+n*(n+1)//2
        block=polys[start:end]
        d=max(v.degree() for v in block)
        assert d>=0
        a=[]
        # (1+z)^d p(lo+(hi-lo)z/(1+z)).
        for v in block:
            t=v(P([lo,hi-lo]))
            a.append(P([t[i] for i in range(d,-1,-1)])(P([1,1])))
        for h in range(d+1):
            positive([[a[max(i,j)*(max(i,j)+1)//2+min(i,j)][h]
                         for j in range(n)] for i in range(n)])
            count+=1
        start=end
    assert start==len(polys)
    return count


cases={4:(233,222,90),5:(245,218,95),6:(253,266,97),7:(267,308,99)}


def read():
    with gzip.open(Path(__file__).with_name('window30.json.gz'),'rt') as f:
        for r in range(4,8):
            t,data=json.loads(next(f))
            assert t==r and len(data)==cases[r][0]
            assert all(isinstance(p,list) and all(type(x) is int for x in p) for p in data)
            yield r,data
        assert not f.read()


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    totals=[0]*5
    for r,data in read():
        t=scalar(r)
        rows,sizes=system(r)
        polys=[P(x) for x in data]
        raw=clear(rows)
        stats=(len(polys),len(sizes),identity(r,raw,polys),t,signs(polys,sizes))
        print(r,stats)
        totals=[a+b for a,b in zip(totals,stats)]
    print('polynomials, blocks, cancellations, scalar checks, positive coefficients',totals)
