"""Verify the (5,8,m-13) interval in raw trace coordinates. Python 3.12, python-flint 0.9."""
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


def system(k):
    assert k==8
    r=5
    j=(5,k,m-k-5)
    b=[2*t for t in j]
    N=2*m
    limits=[K((q+1)*(m-q),m) for q in j]
    ulim=[K(q*(m-q+1),m) for q in j]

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

    rows=E+[F-one*f]
    for s,t in [(0,1),(0,2),(1,2)]:
        for i in range(1,b[s],2):
            rows.extend([w(s,t,i),Q(s,t,i)])
    sizes=[1]*(len(rows)-5)

    def block(n,g):
        sizes.append(n)
        rows.extend(g(i,l)*(2 if i!=l else 1) for i in range(n) for l in range(i+1))
    block(2,lambda i,l:M(i,l,1))
    for h in range(2,5):
        if h==3:block(3,lambda i,l:M(i,l,h))
        else:block(2,lambda i,l:J(i+1,l+1,h))
    for a in range(3):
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
            if u==0 or (u==1 and a==2):
                ratio=ulim[u]/limits[a]
                sub(lambda i,l:D(a,i,l)*ratio-L3(i,l,u+1))

    # The final scalar on the product's two-body operator.
    edge=K(4)
    z=cols[3]
    row=sum((gram(i,j)*edge-D(2,i,j))*(x*y) for i,x in z.items() for j,y in z.items())
    block(1,lambda i,j:row+one*(gain[2]**2*(limits[2]-edge)))
    rows[-1]=rows[-1]+(T(2,2,1)-one*(b[2]**2/N))*100
    return rows,sizes


def psd(M,strict):
    # Eliminate from the top. A zero diagonal forces the row to vanish.
    while M:
        x=M[0][0]
        if x:
            assert x>0
            M=[[x*z-r[0]*y for y,z in zip(M[0][1:],r[1:])] for r in M[1:]]
        else:
            assert not strict and not any(M[0])
            M=[r[1:] for r in M[1:]]


def signs(Y,sizes):
    a=5
    count=0
    t=P([400,1])
    for n in sizes:
        b=a+n*(n+1)//2
        block=[p(t) for p in Y[a:b]]
        for h in range(1+max(p.degree() for p in block)):
            M=[[block[max(i,j)*(max(i,j)+1)//2+min(i,j)][h] for j in range(n)] for i in range(n)]
            psd(M,h==0)
            count+=1
        assert any(block)
        a=b
    assert a==len(Y)
    return count


def det(rows):
    M=[v[:] for v in rows]
    z=K(1)
    for i in range(len(M)):
        t=next(j for j in range(i,len(M)) if M[j][i].a)
        if t!=i:
            M[i],M[t]=M[t],M[i]
            z=-z
        w=M[i][i]
        z=z*w
        for v in M[i+1:]:
            x=v[i]/w
            for h in range(i+1,len(M)):v[h]=v[h]-M[i][h]*x
    return z


def ranks(rows):
    for i in [1,2]:
        start=6+(i-1)*10
        d=det([[row.get((0,i,h),K(0)) for h in range(1,11)] for row in rows[start:start+10]])
        for p in (d.a,d.b):
            z=p(P([400,1]))
            assert z[0] and all(x*z[0]>=0 for x in z.coeffs())
        print('mixed determinant',i,d.a.degree(),d.b.degree())


def verify(k,raw):
    assert all(type(x)==int for row in raw for x in row)
    Y=[P(r) for r in raw]
    rows,sizes=system(k)
    ranks(rows)
    tests=signs(Y,sizes)
    D=P([1])
    for row in rows:
        for v in row.values():
            D=D//D.gcd(v.b)*v.b
    degree=max((D//v.b*v.a).degree() for row in rows for v in row.values())
    print('cleared',degree)
    assert degree<=58 and max(p.degree() for p in Y)<=125
    assert len({key for row in rows for key in row})==68+2*k
    total={}
    for row,p in zip(rows,Y,strict=True):
        for key,v in row.items():
            total[key]=total.get(key,P())+(D//v.b)*v.a*p
    assert not any(total.values()),[key for key,v in total.items() if v]
    print(k,len(Y),len(sizes),tests,len(total),D.degree(),max(p.degree() for p in Y))


from fractions import Fraction as F


def high():
    q=13
    x=F(22,5)
    c=F(1261,100)
    B=sum(F(2*(q-i),i) for i in range(1,q+1))
    assert 1-F(33,390)>F(9,10) and (B/2-12)*F(9,10)>12
    def margin(s):
        return s*(s-1)*x-(B*s-24)*(1/(4*(c-1))+(s-1)/(4*(x-1)))
    a,b,d=map(margin,(2,3,4))
    assert a>0 and 4*b>3*a+d and d+a>2*b
    assert F(338,400)<=F(85,100)
    assert (x-4)*x*x<8
    print('high threshold',B,a,(4*b-3*a-d)/2,(d+a-2*b)/2)


def spectral(s):
    assert 2<=s<=81
    x=F(4)
    e=F(s,12)
    bound=[F(0)]*14
    for t in range(12,0,-1):
        bound[t]=1+bound[t+1]+(25-2*t)*e/t
    B=F(min(25,s))/x*F(85+8*(s-1),100)
    r=F(1261,100)+(s-1)*x
    A=F(1)
    for t in range(1,14):
        assert r>0
        A*=r
        B*=bound[t]
        r-=1+B/(A*t)
        r=F((r*10000)//1,10000)
    assert r>0
    return r


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    high()
    print('least final lower bound, multiplicity',min((spectral(s),s) for s in range(2,82)))
    with gzip.open(Path(__file__).with_name('tail58.json.gz'),'rt') as f:data=json.load(f)
    verify(8,data)
