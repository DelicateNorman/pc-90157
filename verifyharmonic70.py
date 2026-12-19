"""70 orbitals, 14/18. Raw-trace verification. Run with assertions."""
from fractions import Fraction as K
from pathlib import Path
from functools import cache
from math import comb,prod
import gzip,json
from verifytwelve28 import C,Row,one,cap,pd
from harmonicphase70 import overlap,phases
from prefix70 import certify
from excess14 import counts,direct
from outerbound32 import up
overlap=cache(overlap)
params={35:(2963,0)}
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
    assert etas[2]==K(params[m][0],10000)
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
    for a in (K(0),alpha):
        z={0:-1-p+a*K(16,m),3:K(1),4:2-a,5:2-a}
        row=sum((gram(i,l)*edge-D(2,i,l))*(x*y) for i,x in z.items() for l,y in z.items())
        block(1,lambda i,j:row+one*((c-p+a*fee)**2*(c-edge)))
    if sq:block(1,lambda i,l:D(2,0,3)+2*D(2,0,4)+2*D(2,0,5)-D(2,0,0)+one*(-496*p-sq))
    if lower:block(1,lambda i,j1:T(2,2,1)-one*(K(2*(m-16)**2,m)+lower))
    return rows,sizes


def read(t):
    x,lo,h,a,co,price,v,w,den,indices,mults=t
    assert all(type(z) is int for z in [x,lo,h,a,co,price,den,*indices,*mults])
    assert den>0 and indices==sorted(set(indices)) and min(indices)>=0 and max(indices)<len(mults)
    y=[b if i in indices else b*den for i,b in enumerate(mults)]
    assert v[0]==710881850 and v[-1]==296300000
    caps,_=parameters(7,9,19,v,w)
    if h:caps[2]=K(11200-h,1225)
    rows,sizes=raw(7,35,K(x,100),caps,K(price,10000),K(a,1000),K(co,100),K(lo,100))
    pd(y,sizes)
    val={}
    for row,c in zip(rows,y,strict=True):
        for i,z in row.items():val[i]=val.get(i,0)+z*c
    assert len(val)==len(indices) and not any(val.values())
    return len(y),len(sizes),sum(sizes),len(indices)

def shifted(d,g,a,t,low,top,use_shift):
    p=K(240,1190);E=d-p
    def check(x,y,h,u,scale):
        left=((y-p)**2-2*a*(y-p)*h+a*a*u)
        right=(E+a*t)**2
        if scale:right*=1-(d-y)/(E+x-p)
        assert left<=right,('gap',float(g),x,float(y),float(left-right))
    u=g/(8*(low-1))
    if use_shift:
        t0=t-K(2,10000)
        s=K(58,100)
        assert s*(d-K(1,20))>=K(100,21)+t0
    for x in (low,top):
        if not g:
            for y in (low,d):check(x,y,y/20-K(16,35),K(19,35)**2,False)
            continue
        for y in (low,d-K(1,10)):
            check(x,y,y/20-K(16,35),u,low!=top)
        m=d-K(1,10)
        r=up(g*(K(19,80)/(m-1)-K(1,35))/2)
        for y in (m,d-K(1,20) if use_shift else d):
            check(x,y,-r,g/(8*(m-1)),low!=top)
        if use_shift:
            for y in (d-K(1,20),d):
                check(x,y,-t0-s*(d-y),g/(8*(d-K(1,20)-1)),low!=top)

def source():
    with gzip.open(Path(__file__).with_name('harmonic70.jsonl.gz'),'rt') as data:
        return list(map(json.loads,data))

def cover(data,run=True):
    prev=0;totals=[];stats=[];nz=0;profiles=[]
    for i,t in enumerate(data):
        z,h,l,fee,a,x,q,*record=t
        assert all(type(s) is int for s in t[:7])
        assert h>=0 and q>=0 and 250<=x<=535 and (h==0)==(z==0)==(i==0)
        assert a in (66,78) and fee>0 and 0<=l<2000 and h<1500
        new=i==0 or z!=data[i-1][0]
        if new:
            assert z==prev and (not z or z>l>=0)
            prev=l
            nz+=1
            last=x
            for row in data[i+1:]:
                if row[0]!=z:break
                last=row[5]
            g=K(z,1000)
            if h:
                d=K(11200-h,1225)
                if run:
                    count,b=counts(35,d,K(x,100),g)
                    stats.append((count,b))
                    profiles.append(certify(z,h,fee))
            else:
                assert q==0
                d=K(*record[1][2])
                if run:
                    direct(35,d,K(x,100),K(fee,10000))

            shifted(d,g,K(a,100),K(fee,10000),K(last,100),K(x,100),z!=0 and z<=150)
        else:
            assert t[:5]==data[i-1][:5] and x<data[i-1][5]
            p=K(240,1190)
            assert K(data[i-1][6],100)<=(d-p)**2+(K(x,100)-p)**2
        if i+1==len(data) or data[i+1][0]!=z:assert q==0
        if run:
            totals.append(read([x,q,h,l,a,fee,*record]))
            print('raw',z,h,l,fee,a,x,q,*totals[-1])
    assert not prev and nz==28 and len(data)==109
    if run:print('profiles',sum(p[0] for p in profiles),sum(p[1] for p in profiles),min(p[2] for p in profiles))
    print('bands',nz,'records',len(data),'spectral',list(map(sum,zip(*stats))),'integer',list(map(sum,zip(*totals))))
if __name__=='__main__':
    if not __debug__:raise RuntimeError("enable assertions")
    phases()
    cover(source())
