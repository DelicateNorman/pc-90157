"""56 orbitals, half-degrees 8,9,11. Raw-trace verification. Run with assertions."""
from fractions import Fraction as K
from pathlib import Path
from functools import cache
from math import comb,prod
import gzip,json
from verifytwelve28 import C,Row,one,cap,pd
def raw(caps,top=K(2969,500),edge=K(26,25),factor=K(403,400)):
    Hmax=6
    r,k,l=8,9,11
    j=(r,k,l)
    b=[2*t for t in j]
    m=sum(j)
    N=2*m
    limits,ulim=caps[:3],caps[3:]

    deg=b[2]
    def owntrace(t):
        i=min(t,deg-t)
        return Row({(2,2,i):K(1)}) if i else one

    @cache
    def T(s,t,h):
        s,t=sorted((s,t))
        if h>min(b[s],b[t]):return Row()
        if s==t==2:
            return owntrace(h)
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
    f=comb(r+k,r)*C(m-k,r)/C(m,r)*factor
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
    for s,t in [(0,1),(0,2),(1,0),(1,2),(2,0),(2,1)]:
        for h in range(6 if (s,t)==(2,0) else 4,Hmax+1,2):
            moved=j[s]-h//2
            a=3-s-t
            ratio=C(moved+j[a],moved)*C(m-j[a],moved)/C(m,moved)/f
            if (s,t,h) in ((2,0,6),(2,1,4)):ratio=K(1)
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
            if u!=2:
                ratio=K(j[u]*(m-j[u]+1),(q+1)*(m-q))
                if (u,a)!=(1,0):ratio/=factor
                sub(lambda i,l:D(a,i,l)*ratio-L3(i,l,u+1))


    # Mean of the three two-particle removal matrices.
    p=K(sum(comb(t,2) for t in j),3*comb(m,2))
    def mean(i,l):
        return sum(L3(i,l,t) for t in (1,2,3))/3
    block(6,lambda i,l:gram(i,l)*top-mean(i,l))
    v=[-p]+[K(1,3)]*3
    price=sum((gram(i,l)*edge-mean(i,l))*(x*y)
              for i,x in enumerate(v) for l,y in enumerate(v))
    block(1,lambda i,l:price+one*((top-p)**2*(top-edge)))
    return rows,sizes

from verifyedges30 import parameters,direction,monotone,up
from verifyinner30 import boxes

def coefficients(cap=K(4,5),R=K(14,5),V=K(7,20),W=K(91,200)):
    from itertools import permutations
    from math import factorial
    f=K(285532,483)
    tests=0
    for a,s,t in permutations((8,9,11)):
        def beta(i):return C(26,i-1)/C(28,i)
        for w in (0,2):
            for u in range(5-w):
                v=4-w-u
                r=a-w//2
                for b in range(u%2,min(2*s-u,2*t-v)+1,2):
                    l=(2*s-u-b)//2
                    h=(2*t-v-b)//2
                    assert r+l+h==26-b
                    num=factorial(26-b)//(factorial(r)*factorial(l)*factorial(h))
                    sq=num**2/(f*C(26,r)*C(26-b,l)*C(26-b,h))
                    assert sq<cap**2
                    if w==2:
                        if b==0:assert sq*cap**2 < R**2*beta(a)*beta(t if v else s)
                        else:assert sq*cap**2 < (W if u==1 else V)**2
                    tests+=1
    return tests

def modes(H,x):
    tau=K(19,21)
    monotone(tau,x)
    assert x==K(26,25) and H==K(2969,500)
    assert direction(tau,x)<K(318,1000)
    assert direction(tau,(H+x)/2)<K(73,1000)
    def gap(s,h,two=False):
        t=H+(s-1)*x+h
        v=t+K(s,3)
        cost=K(3*73+318,1000) if two else K(s*s*318,1000)
        return 3*t*t/28+3*v*v/56-t-K(s,9)-s*(t+v)/28-(cost-K(s*s,28))/4
    c=gap(3,0)
    a=(gap(4,0)-gap(2,0))/2
    b=(gap(3,1)-gap(3,-1))/2
    d,e=gap(4,0)-a-c,gap(3,1)-b-c
    g=gap(4,1)-c-a-b-d-e
    value=gap(2,0,True)
    slope=(gap(2,1,True)-gap(2,-1,True))/2
    assert min(c,a,b,d,e,g,value,slope)>0
    return value,slope,c,a,b,d,e,g

def head(j,eta,P,H,tau,lp):
    assert len(lp)==7
    v=[i*up(H*direction(tau,H)) for i in range(29)]
    count=0
    for d,row in enumerate(lp):
        assert len(row)==19+(d==2) and all(type(z) is int for z in row)
        n=28-d
        fees=[K(z,10**9) for z in row]
        assert min(fees[4:])>=0
        moves=[(a,b,q) for q in [1,2] for a in range(3) for b in range(3)
               if a!=b and (a<2 or (q==2 and b==1))]
        for i,k in enumerate(j):
            for w in range(2*d+1):
                for b in range(w%2,2*k-w+1,2):
                    z=(2*k-w-b)//2
                    t=n-b-z
                    assert min(t,z)>=0
                    cost=fees[i]+fees[3]*w
                    beta=C(n,z)/C(28,k) if not b else 0
                    if not b:
                        cost+=beta*(sum(fees[4:10:2]) if w in (0,2*d) else fees[4+2*i] if w==2 else 0)
                        if w in (0,2,2*d):cost+=beta*fees[5+2*i]
                    for value,(a,c,q) in zip(fees[10:19],moves,strict=True):
                        r=C(j[a],q)*C(28-j[a]+q,q)/(C(j[c]+q,q)*C(28-j[c],q))
                        cost+=value*((i==a)*C(z,q)*C(t+q,q)-(i==c)*r*C(t,q)*C(z+q,q))/C(n,q)
                    if d==2:
                        if not b:extra=(w==2)+K(14,5)*beta*(6 if w in (0,4) else 2)
                        else:extra=-K(7,20) if w in (0,2) else -K(91,200) if w==1 else 0
                        cost+=fees[19]*extra
                    assert cost>=z*(1+t),(i,w,b,d,cost-z*(1+t))
                    count+=1
        upper=sum(fees[:3])+2*d*fees[3]+P*sum(fees[4:10:2])
        upper+=sum(e*e*f for e,f in zip(eta,fees[5:10:2],strict=True))
        if d==2:upper+=K(84,5)*P*fees[19]
        v[n]=min(v[n],up(upper/3))
    for i in range(27,0,-1):v[i]=min(v[i],v[i+1])
    rates=[]
    for i in range(28):
        rates.append((v[i+1]-v[i],1))
        while len(rates)>1 and rates[-2][0]<rates[-1][0]:
            b,m=rates.pop()
            a,n=rates.pop()
            rates.append(((a*n+b*m)/(n+m),n+m))
    z=[q for q,r in rates for _ in range(r)]
    assert min(z)>=0 and z==sorted(z,reverse=True)
    assert all(sum(z[:i])>=v[i] for i in range(29))
    gap=H-sum(u*u for u in z)
    assert gap>0
    return count,gap

def bound(tree,lp,w):
    eta=[595,560,504]
    j=(8,9,11)
    H=K(2969,500)
    P=K(37,100)
    _,cases=parameters(*j,[569273096,*[v*10**6 for v in eta]],w)
    checks,gap=head(j,[K(i,1000) for i in eta],P,H,K(19,21),lp)
    stats=boxes(tree,j,eta,P)
    return stats,checks,gap,cases,coefficients(),modes(H,K(26,25))

def read(row):
    tree,lp,w,den,I,Y=row
    assert len(w)==6 and len(I)==114 and len(Y)==855 and den>0
    assert all(type(i) is int for i in [den,*I,*Y])
    assert all(len(p)==2 and all(type(i) is int and i>0 for i in p) for p in w)
    assert 0<=I[0]<=I[-1]<len(Y) and I==sorted(set(I))
    a=[K(*p) for p in w]
    y=[v if i in I else v*den for i,v in enumerate(Y)]
    g,h=raw(a)
    assert len(y)==len(g),(len(y),len(g))
    pd(y,h)
    V={}
    for r,c in zip(g,y,strict=True):
        for k,u in r.items():V[k]=V.get(k,0)+u*c
    assert len(V)==len(I) and not any(V.values())
    return len(y),len(h),sum(h),len(V),bound(tree,lp,w)

def source():
    with gzip.open(Path(__file__).with_name('cov56.json.gz')) as f:return json.load(f)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print('direct',read(source()))
