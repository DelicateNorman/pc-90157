"""64 orbitals, 14/18. Raw-trace verification. Run with assertions."""
from fractions import Fraction as K
from pathlib import Path
from functools import cache
from math import comb,prod
import gzip,json
from verifytwelve28 import C,Row,one,cap,pd
from math import comb,ceil
from outerbound32 import slopes,up
from covarbound32 import coeff
Q=K
params={32:(334,0,19)}
@cache
def overlap(m,sigma):
    k0,_,offset=params[m]
    k,e=Q(k0,1000),Q(offset,1000)
    T=3*sigma/(2-sigma)
    assert 0<e<k<1<T
    prices=[]
    for i in range(1,10):
        p,q,h=[Q(comb(j,i),comb(m-j,i)) for j in [7,9,m-16]]
        det=k*k-e*e-p*q
        assert det>0
        prices.append(h*((k+e)*p+(k-e)*q+(-2 if i==1 else 2)*p*q)/det)
    a,b,c,d=[Q(comb(16,i),comb(m,i)) for i in range(1,5)]
    slope=a-7*b+12*c-6*d
    assert slope<0 and 3*(b-2*c+d)+slope/m<(a-b)**2*Q(43,25)**2
    B,D,*tail=prices
    assert B>D>=max(tail)
    def M(y):return D*(1-y*y)+(B-D)*(y*y+Q(7,5)*y)
    def f(y):
        x=(T-y)/2
        L=k-y+(1-k+e*e/(1+k))*x*x
        return L*M(y)-2*x*x*(1-y)**2
    top=max(max(coeff(f,k+(1-k)*i/8,k+(1-k)*(i+1)/8,4)) for i in range(8))
    assert top<0
    return top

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
    assert etas[2]==K(params[m][0],1000)
    overlap(m,s)
    for i,e in enumerate(etas[:2]):
        z=(y-e)**2
        assert 0<e<min(1,y) and z<4*e and (4*e-z)**2>o[i-1]*o[i-2]*(4-z)**2
    assert len(w)==6 and all(type(h) is int and h>0 for pair in w for h in pair)
    d=[K(x,y) for x,y in w]
    checks=[cap(m,q,e,h) for q,e,h in zip((*j,*(m-x for x in j)),etas*2,d,strict=True)]
    return d,checks


def raw(r,m,edge,caps,fee,lower,alpha,sq):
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
    for a in ((K(0),alpha) if edge else ()):
        z={0:-1-p+a*K(16,m),3:K(1),4:2-a,5:2-a}
        row=sum((gram(i,l)*edge-D(2,i,l))*(x*y) for i,x in z.items() for l,y in z.items())
        block(1,lambda i,j:row+one*((c-p+a*fee)**2*(c-edge)))
    if sq:block(1,lambda i,l:D(2,0,3)+2*D(2,0,4)+2*D(2,0,5)-D(2,0,0)+one*(-496*p-sq))
    if lower:block(1,lambda i,j1:T(2,2,1)-one*(K(2*(m-16)**2,m)+lower))
    return rows,sizes


def read(t):
    _,a,x,price,lo,v,w,den,indices,mults=t
    h,co=737,66
    assert all(type(z) is int for z in [x,lo,h,a,co,price,den,*indices,*mults])
    assert den>0 and indices==sorted(set(indices)) and min(indices)>=0 and max(indices)<len(mults)
    y=[b if i in indices else b*den for i,b in enumerate(mults)]
    assert v[0]==675697370 and v[-1]==334000000
    caps,_=parameters(7,9,16,v,w)
    if h:caps[2]=K(8704-h,1024)
    rows,sizes=raw(7,32,K(x,100),caps,K(price,10000),K(a,1000),K(co,100),K(lo,100))
    pd(y,sizes)
    val={}
    for row,c in zip(rows,y,strict=True):
        for i,z in row.items():val[i]=val.get(i,0)+z*c
    assert len(val)==len(indices) and not any(val.values())
    return len(y),len(sizes),sum(sizes),len(indices)
from phase64 import phases

d=K(8704-737,1024)
p=K(15,62)
rows=[[0,0,0,0,8600],[0,650,0,0,0],[650,250,350,410,0],[250,105,266,241,0],[105,45,231,153,0],[45,15,220,100,0],[15,0,210,58,0]]

def profiles():
    V=[i*up(Q(4,17)/(d-1)) for i in range(33)]
    V[32]=up(Q(23342,100)/d)
    V[30]=up((225*64+62*Q(23567,100))/(126*d))
    for n in range(21,30):
        price=120 if n==29 else 0
        b=32-n
        A=max((16-j)*(n-15+j)-min(n,price*Q(comb(n,16-j),comb(32,16))) for j in range(b+1))
        A=max(A,max((15-j)*(n-15+j) for j in range(b)))
        V[n]=min(V[n],up((A+price*Q(334,1000)**2)/d))
    for i in range(31,0,-1):V[i]=min(V[i],V[i+1])
    v=slopes(V)
    a=sum(x*x for x in v)
    assert a<1
    print('prefix',ceil(10**10*a))

def spectral(z,lo,xc,tc,sc):
    assert sc==0 and xc and tc and 0<=lo<z
    x,g,t=Q(xc,100),Q(z,1000),Q(tc,10000)
    a=Q(33,50)
    s=Q(5,8)
    B=Q({650:216,250:160,105:118,45:81,15:49}[z],1000)
    c=Q(4,17)
    h=(5*x+9*d)/14
    assert 1<x<h<d and c/(h-1)<Q(1,20)
    for y,u in [(d,x),(h,h)]:
        A=c/(y-1)
        F=c/(u-1)
        for b in [s,s*s]:
            assert 0<=2*g*((1+2*b)*A+b*b*F-(1+b)**2/32)<B*B
        assert (2*y+1+2*s*(y+u+1))*A+s*s*(2*u+1)*F<Q(1635,1000)
    T=d+s*x
    gap=(T*T+(T-B)**2)/16-d-s*s*x-Q(1635,1000)-B/2
    assert T>B and gap>0 and (2*T-B)*s/8>s*s+s/10
    # Upper bound for the squared norm on the leading eigenmode, y>=x.
    b=d-Q(1,10)
    U=g/(8*(x-1))
    r=up(g*(c/(b-1)-Q(1,32))/2)
    for f in [Q(0),a]:
        M=(d-p+f*t)**2
        for y in (x,b):
            assert (y-p)**2-2*f*(y-p)*(y/17-Q(1,2))+f*f*U<=M
        assert (d-p)**2+2*f*(d-p)*r+f*f*U<=M
        assert Q(9,5)*(86-M)<M
    return gap

def source():
    with gzip.open(Path(__file__).with_name('dual64.jsonl.gz')) as f:
        return [json.loads(line) for line in f]

def check(data):
    assert [r[:5] for r in data]==rows
    assert rows[0][4]==8600 and rows[1][0]==rows[-1][1]==0
    assert all(u[1]==v[0] for u,v in zip(rows[1:],rows[2:]))
    gap=min(spectral(*s) for s in rows[2:])
    print('joint clearance',int(gap*10**9))
    return [sum(r) for r in zip(*(read(t) for t in data),strict=True)]

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    phases()
    profiles()
    print('direct comparison',check(source()))
