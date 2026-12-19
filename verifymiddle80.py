"""80 orbitals, 16/16. Raw-trace verification. Run with assertions."""
from fractions import Fraction as K
from pathlib import Path
from functools import cache
from math import comb,prod
import gzip,json
from verifytwelve28 import C,Row,one,cap,pd
from outerbound32 import up
from prefix80 import certify
from sectors80 import sectors
from mixed80 import check as mixed
from sine80 import verify as first

def phases():
    first()
    mixed()

def parameters(v,w):
    assert v==[452,1000,2141,10000]
    assert len(w)==6 and all(len(k)==2 and all(type(a) is int and a>0 for a in k) for k in w)
    caps=[K(*r) for r in w]
    for i,a in enumerate([8,8,24,32,32,16]):
        cap(40,a,K(452,1000) if i%3!=2 else K(2141,10000),caps[i])
    return caps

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

    rows=E+[F-one*f,one,T(0,1,16)-one]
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
            if u<2:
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
    z,a,h,x,price,lo,v,w,den,indices,mults=t
    m=40;co=90
    assert all(type(z) is int for z in [x,lo,h,a,co,price,den,*indices,*mults])
    assert den>0 and indices==sorted(set(indices)) and min(indices)>=0 and max(indices)<len(mults)
    y=[b if i in indices else b*den for i,b in enumerate(mults)]
    caps=parameters(v,w)
    if h:caps[2]=K(16*m*(m-15)-h,m*m)
    rows,sizes=raw(8,m,K(x,100),caps,K(price,10000),K(a,1000),K(co,100),K(lo,100))
    pd(y,sizes)
    val={}
    for row,c in zip(rows,y,strict=True):
        for i,z in row.items():val[i]=val.get(i,0)+z*c
    assert len(val)==len(indices) and not any(val.values())
    return len(y),len(sizes),sum(sizes),len(indices)

def triangle(m,d,x,g):
    v=K(3,4);s=1+v
    mu=K(16,m);b=1-2*mu
    c=K(m-16,4*(m-15));h0=(4*mu-1)/2
    def coeff(t):return (3*(t+s*b)/(m-16)+t/16)/2-s/m
    def visit(l,r,t,w):
        t=max(t,x+K(3,2)*(d-r))
        l=max(l,t)
        w=min(w,r)
        if t>w or l>r:return 0
        a=c/(l-1)
        f=c/(t-1)
        assert f>=a>=K(1,m)
        T=l+v*t
        U=T+s*b
        top=r+v*w
        W=coeff(top)
        assert coeff(T)>h0>0
        def mass(i,j):
            return 2*((i*i+2*i*j)*a+j*j*f-(i+j)**2/m)
        error=up(g*mass(W-h0,v*(W-v*h0)))
        rhs=r+v*v*w+(1+v*v)*mu*b+s/m*(2*top+s*b)+mass(1,v)/8+error
        if T*T/16+U*U/(m-16)>rhs:return 1
        assert max(r-l,w-t)>K(1,10**6)
        if r-l>=w-t:
            h=(r+l)/2
            return visit(l,h,t,w)+visit(h,r,t,w)
        h=(t+w)/2
        return visit(l,r,t,h)+visit(l,r,h,w)
    return visit((2*x+3*d)/5,d,x,d)

def spectral(z,l,h,xc,tc,s):
    m=40
    d=K(16000-h,1600)
    t=K(tc,10000);x=K(xc,100);g=K(z,1000)
    assert tc==550 or -150<=tc<400
    assert s==0 and 1<x<d-K(11,200)
    mu=K(16,40);p=K(240,40*39)
    b=d if tc==550 else d-K(11,200)
    assert d<=10
    for a in [K(0),K(9,10)]:
        M=(d-p+a*t)**2
        assert 126>M>3*K(126,5) and 39*a<=62
        for low,hi in [(x,4),(4,b)]:
            assert low<hi
            for w in (low,hi):
                assert (w-p)**2-2*a*(w-p)*(w/25-mu)+a*a*g/(8*(low-1))<=M
        if tc!=550:
            l=K(9,10)
            assert K(500,63)+t-K(1,2500)<=l*b
            # lower bound -t+.0004-.9(d-y)
            assert 2*(d-p)*(1-a*l)+2*a*(t-K(1,2500))>0
            for w in (b,d):
                assert (w-p)**2+2*a*(w-p)*(t-K(1,2500)+l*(d-w))+a*a*g/(8*(b-1))<=M
    return triangle(40,d,x,g)


def source():
    with gzip.open(Path(__file__).with_name('middle80.jsonl.gz')) as f:
        return list(map(json.loads,f))

def cover(data,run=True):
    assert len(data)==43 and all(len(r)==11 and all(type(x) is int for x in r[:6]) for r in data)
    assert data[0][:6]==[0,1600,0,0,0,0] and data[1][:6]==[0,0,0,0,0,12600]
    end=1600
    for z,l,h,e,t,s,*_ in data[2:]:
        assert z==end and 0<=l<z and 0<h<=1780 and not s and e>100
        end=l
    assert end==0
    if not run:return
    phases()
    sectors()
    stats=[]
    for row in data:
        z,l,h,e,t,s=row[:6]
        summary=read(row)
        if not z:counts=[0,10**9,0,10**9,0]
        else:counts=[*certify(z,h,t),spectral(z,l,h,e,t,s)]
        stats.append([*summary,*counts])
        print('row',*row[:6],*summary,*counts)
    return [(min if i in (5,7) else sum)(r) for i,r in enumerate(zip(*stats))]

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print('direct',cover(source()))
