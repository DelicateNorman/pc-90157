"""Verify the middle-cut intervals in raw trace coordinates. Python 3.12, python-flint 0.9."""
from flint import fmpz_poly as P
from pathlib import Path
from functools import cache
from math import comb
import json
import gzip

class R:
    __slots__=('a','b')
    def __init__(self,a,b=P([1])):
        if type(a)!=P:a=P([int(a)])
        assert b
        c=a.gcd(b)
        if b.leading_coefficient()<0:c=-c
        self.a=a//c
        self.b=b//c
    def __add__(self,t):
        if type(t)!=R:t=R(t)
        return R(self.a*t.b+self.b*t.a,self.b*t.b)
    __radd__=__add__
    def __neg__(self):return R(-self.a,self.b)
    def __sub__(self,t):return self+(-t)
    def __rsub__(self,t):return t+(-self)
    def __mul__(self,t):
        if type(t)!=R:t=R(t)
        return R(self.a*t.a,self.b*t.b)
    __rmul__=__mul__
    def inv(self):return R(self.b,self.a)
    def __truediv__(self,t):
        if type(t)!=R:t=R(t)
        return self*t.inv()
    def __rtruediv__(self,t):return self.inv()*t
    def __pow__(self,n):
        if n<0:return self.inv()**(-n)
        return R(self.a**n,self.b**n)


m=R(P([0,1]))


def K(x,y=1):return (x if type(x)==R else R(x))/y


def C(a,b):
    if type(a)==int:return R(comb(a,b))
    p=K(1)
    for i in range(b):p=p*(a-i)/(i+1)
    return p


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


def system(edge):
    r,k,N=6,6,2*m
    j=(r,k,m-r-k)
    b=[2*t for t in j]
    limits=[K((q+1)*(m-q),m) for q in j]
    ulim=[K(q*(m-q+1),m) for q in j]

    @cache
    def T(s,t,h):
        s,t=sorted((s,t))
        s,t=map(lambda i:0 if i==1 else i,(s,t))
        if s!=2 and h>b[s]:return Row()
        if s==t and s!=2:
            h=min(h,b[s]-h)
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

    def L(a):
        s,t=[j[v] for v in range(3) if v!=a]
        v=[K(1),-C(s,3)*t/(s*C(t,3)),C(s,3)*(t-s)/(s*C(s+t,3))]
        D=H(a,4)
        return sum(D[i][l]*(v[i]*v[l]) for i in range(3) for l in range(3))

    rows=[E[0],E[2],E[3],F-one*f]
    rows.extend(Q(0,0,i) for i in range(1,12,2))
    for i in range(1,12,2):rows.extend([w(0,2,i),Q(0,2,i)])
    sizes=[1]*(len(rows)-3)

    def block(n,g):
        sizes.append(n)
        rows.extend(g(i,l)*(2 if i!=l else 1) for i in range(n) for l in range(i+1))
    block(1,lambda i,l:M(0,0,1))
    for h in range(2,5):
        if h%2==0:
            g=C(m-12,h//2)*C(12,h//2)/(C(6,h//2)*C(m-6,h//2))
            def pr(i,l):
                x=M(2*i,2*l,h)
                if i:x-=M(0,2*l,h)*g
                if l:x-=M(0,2*i,h)*g
                if i and l:x+=M(0,0,h)*(g*g)
                return x
            block(1,lambda i,l:pr(1,1))
        else:block(2,lambda i,l:M(2*i,2*l,h))
    for a in (0,2):
        block(2 if not a else 1,lambda i,l:G(a,i,l))
        if not a:block(1,lambda i,l:L(a))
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
        return L3(i,l,a+4) if a<2 else gram(i,l)-L3(i,l,4)*2
    def D(a,i,l):return gram(i,l)+L3(i,l,a+1)-2*Z(a,i,l)
    for a in (0,2):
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
            if l<2:return gram(i-2,1 if (s,t)[l]<2 else 3)
            return D(a,i-2,l-2)
        def lift(V,fn):
            @cache
            def tab(i,l):return fn(max(i,l),min(i,l))
            def g(i,l):return sum(tab(s,t)*(x*y) for s,x in V[i].items() for t,y in V[l].items())
            block(len(V),g)
        def ptr(i):return Row({i:K(1)})
        C0=ptr(1)-ptr(0)*(C(6,2)/C(m,2))
        C2=ptr(3)+4*ptr(4)-ptr(0)*(1+C(12,2)/C(m,2))
        Z0=ptr(4)-ptr(0)*K(6,m)
        g=[K(t*(m-t),m-1) for t in j]
        J=C2-C0*(g[2]/g[0])
        basis=[ptr(0),C0,J,Z0]
        V=[]
        for i,t0 in enumerate([s,t] if a==0 else [s]):
            c0=C(j[t0],2)/C(m-q,2)
            alpha=(g[t0]-c0*g[a])/(K((q+1)*(m-q),m)*g[0])
            V.append(ptr(i)-ptr(2)*c0-Row({l+2:x*alpha for l,x in C0.items()}))
        V+=[Row({l+2:x for l,x in col.items()}) for col in basis[2:]]
        lift(V,inv)
        def quad(fn):lift([C0,C2,Z0],fn)
        lift(basis[2:],lambda i,l:L3(i,l,a+1))
        quad(lambda i,l:gram(i,l)*limits[a]-D(a,i,l))
        quad(lambda i,l:gram(i,l)*ulim[a]-L3(i,l,a+1))
        quad(lambda i,l:Z(a,i,l)*(m+1-q)-L3(i,l,a+1))
        quad(lambda i,l:(gram(i,l)-Z(a,i,l))*(q+1)-D(a,i,l))
        if a==2:
            c=6;u0=5
            ratio=C(u0+c,u0)*C(m-c,u0)/C(m,u0)/f
            quad(lambda i,l:D(a,i,l)*ratio-L3(i,l,1))
        else:
            ratio=K(6*(m-5),7*(m-6))
            quad(lambda i,l:D(a,i,l)*ratio-L3(i,l,1))
    c=limits[2]
    p=C(12,2)/C(m,2)
    z={0:-1-p,3:1,4:4}
    row=sum((gram(i,j)*edge-D(2,i,j))*(x*y) for i,x in z.items() for j,y in z.items())
    block(1,lambda i,j:row+one*((c-p)**2*(c-edge)))
    return rows,sizes


def clear(rows):
    den=P([1])
    for row in rows:
        for v in row.values():den=den//den.gcd(v.b)*v.b
    rows=[{k:v.a*(den//v.b) for k,v in row.items()} for row in rows]
    degree=max(x.degree() for row in rows for x in row.values())
    print('denominator degree',den.degree(),'cleared degree',degree)
    return rows


def positive(block):
    while block:
        q=block[0][0]
        assert q>0
        block=[[q*x-row[0]*y for x,y in zip(row[1:],block[0][1:])] for row in block[1:]]


def signs(Y,sizes,lo,hi):
    count=0
    start=3
    A=P([lo,hi])
    B=P([1,1])
    for n in sizes:
        end=start+n*(n+1)//2
        D=max(p.degree() for p in Y[start:end])
        assert D>=0
        Z=[]
        for p in Y[start:end]:
            Z.append(sum((p[i]*A**i*B**(D-i) for i in range(D+1)),P()))
        for h in range(D+1):
            positive([[Z[max(i,j)*(max(i,j)+1)//2+min(i,j)][h]
                       for j in range(n)] for i in range(n)])
            count+=1
        start=end
    assert start==len(Y)
    return count


def verify(data,rows,sizes):
    lo,hi,y=data
    assert all(type(z) is int for p in y for z in p)
    Y=[P(p) for p in y]
    total={}
    for row,t in zip(rows,Y,strict=True):
        for i,v in row.items():total[i]=total.get(i,P())+v*t
    assert len(total)==33 and not any(total.values())
    return max(t.degree() for t in Y),signs(Y,sizes,lo,hi)

def spectral(n):
    from fractions import Fraction as F
    c=F(12*(n-11),n)
    x=F(43 if n<49 else 41,10)
    A=B=F(0)
    for i in range(12,1,-1):
        t=1-F(2*(i+1),i*(n-11+i))
        assert 0<t<1
        A=1+t*A
        B=F(2*(12-i),i)+t*B
    def margin(s):
        return s*(c+(s-1)*x-1-A)-(s*(B+22)-22)*(1/(4*(c-1))+(s-1)/(4*(x-1)))
    a,b,d=map(margin,(2,3,4))
    assert 1<x<c and a>0 and d+a>2*b and 4*b>d+3*a


knots=[28,49,100,300,1500,5000,15000,30000]

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    for n in range(28,651):spectral(n)
    with gzip.open(Path(__file__).with_name('middle66.json.gz'),'rt') as f:data=json.load(f)
    count=0
    for a,b,record in zip(knots[:-1],knots[1:],data,strict=True):
        assert record[:2]==[a,b]
        if a in (28,49):
            rows,sizes=system(K(43 if a==28 else 41,10))
            rows=clear(rows)
        deg,blocks=verify(record,rows,sizes)
        count+=blocks
        print(a,b,deg,blocks)
    from fractions import Fraction as F
    from math import prod
    t=prod(F(2*b-i,2*b-i-12) for i in range(1,12,2))
    print(count,'coefficient matrices; factor',float(t))
    assert t<F(100121,100000)
