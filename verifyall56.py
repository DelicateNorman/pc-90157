"""56 orbitals, half-degrees 9,9,10. Raw-trace verification. Run with assertions."""
from fractions import Fraction as K
from pathlib import Path
from functools import cache
from math import comb,prod
import gzip,json
from verifytwelve28 import C,Row,one,cap,pd
def raw(caps,branch,top=K(3112,525),edge=K(11,10),factor=K(1,1)):
    Hmax=6
    r,k,l=9,9,10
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
    rows.append(T(0,1,18)-one)
    for s,t in [(0,1),(0,2),(1,2)]:
        for i in range(b[s]+1):
            rows.extend([w(s,t,i),Q(s,t,i)])
    for s,t in [(0,1),(0,2),(1,0),(1,2),(2,0),(2,1)]:
        for h in range(4,Hmax+1,2):
            moved=j[s]-h//2
            a=3-s-t
            ratio=C(moved+j[a],moved)*C(m-j[a],moved)/C(m,moved)/f
            for i in range(3):
                hole=sum(T(t,i,u)*((-1)**u*C(b[i]-u,h-u)) for u in range(h+1))
                rows.append(hole*ratio-T(s,i,h))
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
            if u!=a:
                ratio=K(j[u]*(m-j[u]+1),(q+1)*(m-q))
                sub(lambda i,l:D(a,i,l)*ratio-L3(i,l,u+1))


    a=K(221,1000);u=K(147,1000)
    l=C(18,2)+C(20,2);d=C(38,2)
    x=sum(T(1,2,h)*((-1)**h*comb(h,2)) for h in range(2,19))
    e=(S(2,1,2)+S(1,2,2)+2*x)/f/4-(F-one*f)*(l*l/(4*d*f))
    e=e-a*l*one-u*(gram(1,1)+gram(1,3))+a*a*D(0,0,0)+2*a*u*D(0,0,1)+u*u*D(0,1,1)
    delta=T(0,0,1)-one*K(324,56)
    h=K(1,8)
    W=T(0,0,2)-one*(306*h-1540*h*h)
    V3=L3(1,1,1)-2*h*T(0,0,2)+one*h*h*153
    val=[W-one*K(484,10),K(607,100)*W-V3-one*K(865,10),63*e-M(0,0,3)*K(67,1000)-M(0,2,3)+one*21+delta*81][branch]
    block(1,lambda i,j:val)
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

from math import factorial,isqrt
def grid(s,b):
    return K(isqrt(int(s*b*b))+1,b)

def branches(d,tree):
    j=(9,9,10)
    n=28-d
    P=K(345,1000)
    eta=[K(e,1000) for e in [547,547,515]]
    # Entries are (slot, outside count, primitive degree, raising index).
    L=[(i,v,l,(2*k-v-l)//2)for i,k in enumerate(j)for v in range(2*d+1)
       for l in range(v%2,2*k-v+1,2)]
    tests=[];parts=[];initial=[]
    for pos,(i,v,l,r) in enumerate(L):
        if l>1:continue
        tests.append(pos)
        terms=[]
        for h,(s,u,p,a) in enumerate(L):
            if s!=(i+1)%3:continue
            for k,(t,w,q,b) in enumerate(L):
                if t!=(i+2)%3 or v+u+w!=2*d or abs(p-q)!=l:continue
                M=max(p,q)
                assert r+a+b==n-M
                Z=factorial(n-M)//(factorial(r)*factorial(a)*factorial(b))
                gamma=M if l else 1
                if M==2 and l and (u if p==2 else w) in (0,2*d):gamma=1
                ext=K(1)
                if min(v,u,w)>=2:
                    ext={(2,2,2):K(4,3),(2,2,4):K(3,2),(2,3,3):K(4,3)}[tuple(sorted([v,u,w]))]
                sq=Z**2*gamma*ext/(K(1570426,2415)*C(n-l,r)*C(n-p,a)*C(n-q,b))
                terms.append((h,k,sq))
        bound=1 if l else grid(max(a[2]for a in terms),10000)
        initial.append((0,bound))
        parts.append([(h,k,grid(z,10**14)) for h,k,z in terms])
    assert len(tests)==3*(2*d+1)
    moves=[(a,b,q) for q in [1,2] for a in range(3)for b in range(3)
           if a!=b]
    cap=K([0,15632,15198,14485,13546][d],100)
    leaves=0;slack=cap
    def leaf(H,raw,y):
        nonlocal leaves,slack
        k0=sum(i==0 for i,v,l,r in L)
        rates=raw[4:4+k0]
        raw=raw[:4]+raw[4+k0:]
        off=22
        assert len(raw)==off+3*len(tests)+40*(d in (2,3)) and len(y)==len(L)
        assert all(type(t)is int for t in raw+y) and min(raw[4:])>=0 and min(y)>0
        f=[K(v,10**11) for v in raw]
        cost=sum(f[:3])+2*d*f[3]+sum(f[4:10:2])*P+sum(x*x*z for x,z in zip(eta,f[5:10:2]))
        if d==2:cost+=(K(39,100)**2-eta[0]**2)*(f[5]+f[7])
        diag=[]
        for i,v,l,z in L:
            t=n-l-z
            val=f[i]+v*f[3]-z*(t+1)
            beta=C(n,z)/C(28,j[i]) if not l else 0
            if not l:
                val+=beta*(sum(f[4:10:2]) if v in (0,2*d) else f[4+2*i] if v==2 else 0)
                if v in (0,2,2*d):val+=beta*f[5+2*i]
            for fee,(a,c,q) in zip(f[10:22],moves,strict=True):
                ratio=C(j[a],q)*C(28-j[a]+q,q)/(C(j[c]+q,q)*C(28-j[c],q))
                val+=fee*((i==a)*C(z,q)*C(t+q,q)-(i==c)*ratio*C(t,q)*C(z+q,q))/C(n,q)
            diag.append(val)
        for k,u in enumerate(rates):
            assert type(u)is int and L[k][0]==0 and L[k0+k][0]==1 and L[k][1:]==L[k0+k][1:]
            diag[k]+=K(u,10**11)
            diag[k0+k]-=K(u,10**11)
        out=[a*b for a,b in zip(diag,y)]
        for ix,(t,(a,b),terms) in enumerate(zip(tests,H,parts,strict=True)):
            high,low,charge=f[off+3*ix:off+3*ix+3]
            out[t]+=y[t]*(high-low+charge)
            cost+=high*b*b-low*a*a-charge*a*b
            for h,k,c in terms:
                rate=c*charge*(a+b)/2
                out[h]-=y[k]*rate
                out[k]-=y[h]*rate
        if d in (2,3):
            # Nine auxiliary products Z_i D_t in row-major order.
            at=off+3*len(tests)
            prices=f[at:at+36]
            tangents=f[at+36:]
            price=sum(tangents)
            def loc(i,u):
                s=(2*d+1)*i+u
                k=tests[s]
                assert L[k]==(i,u,0,j[i]-u//2)
                return k,C(n,j[i]-u//2)/C(28,j[i]),H[s]
            for i in range(3):
                a,b,(x,y0)=loc(i,0)
                for t in range(3):
                    h,e,(w,v)=loc(t,2)
                    z=price*(1 if i==t else -K(n+1-j[t],n+1-j[i]))
                    ix=4*(3*i+t)
                    for (u,r,sign),fee in zip(((x,w,-1),(y0,v,-1),(x,v,1),(y0,w,1)),prices[ix:ix+4],strict=True):
                        g=sign*fee
                        z+=g
                        out[a]-=g*r*r*e*b*y[a]
                        out[h]-=g*u*u*b*e*y[h]
                        cost-=g*u*u*b*r*r*e
                    cost+=max(0,-z)
            for p,fee in zip((P/3,2*P/5,9*P/20,P/2),tangents,strict=True):
                slope=(P-p)*(P-3*p)/P
                cost+=fee*(p*(P-p)**2/P-slope*p)
                for i in range(3):
                    a,b,_=loc(i,0)
                    out[a]-=fee*slope*b*y[a]
            for i in range(3):
                a,_,(_,R)=loc(i,2*d-2)
                s,t=(i+1)%3,(i+2)%3
                def squared(s,t):
                    r,h,k=j[i]-d+1,j[s],j[t]-1
                    num=C(n,r)*C(n-r,h)
                    return num**2/(K(1570426,2415)*C(n,r)*C(n,h)*C(n,k)*loc(s,0)[1]*loc(t,2)[1])
                rate=K(n+1-j[t],n+1-j[s])
                assert squared(s,t)==rate**2*squared(t,s)
                weight=price*rate/squared(s,t)
                out[a]+=weight*y[a]
                for h,k,c in parts[(2*d+1)*i+2*d-2]:
                    if L[h][2]:
                        assert L[k][2]==L[h][2]
                        out[h]-=weight*R*c*y[k]
                        out[k]-=weight*R*c*y[h]
        assert min(out)>0 and cost<3*cap,(min(out),cost-3*cap)
        leaves+=1;slack=min(slack,cap-cost/3)
    it=iter(tree)
    def visit(H):
        z=next(it,None)
        assert isinstance(z,list) and len(z)==2
        i,t=z
        if type(i) is int:
            assert 0<=i<len(H) and type(t)is int
            a,b=H[i];m=K(t,10000)
            assert a<m<b
            visit(H[:i]+[(a,m)]+H[i+1:])
            visit(H[:i]+[(m,b)]+H[i+1:])
        else:leaf(H,i,t)
    visit(initial)
    assert next(it,it)is it
    return cap,(leaves,len(L),sum(map(len,parts)),slack)


def modes(H,x):
    tau=K(9,10)
    monotone(tau,x)
    assert x==K(11,10) and H==K(3112,525)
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
    count=0;stats=[]
    for d,row in enumerate(lp):
        if 1<=d<=4:
            cap,r=branches(d,row)
            v[28-d]=min(v[28-d],up(cap))
            stats.append(r)
            continue
        assert len(row)==22 and all(type(z) is int for z in row)
        n=28-d
        fees=[K(z,10**9) for z in row]
        assert min(fees[4:])>=0
        moves=[(a,b,q) for q in [1,2] for a in range(3) for b in range(3)
               if a!=b]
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
                    for value,(a,c,q) in zip(fees[10:22],moves,strict=True):
                        r=C(j[a],q)*C(28-j[a]+q,q)/(C(j[c]+q,q)*C(28-j[c],q))
                        cost+=value*((i==a)*C(z,q)*C(t+q,q)-(i==c)*r*C(t,q)*C(z+q,q))/C(n,q)
                    assert cost>=z*(1+t),(i,w,b,d,cost-z*(1+t))
                    count+=1
        upper=sum(fees[:3])+2*d*fees[3]+P*sum(fees[4:10:2])
        upper+=sum(e*e*f for e,f in zip(eta,fees[5:10:2],strict=True))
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
    return (count,stats),gap

def bound(tree,lp,w):
    eta=[547,547,515]
    j=(9,9,10)
    H=K(3112,525)
    P=K(345,1000)
    _,cases=parameters(*j,[526315791,*[v*10**6 for v in eta]],w)
    checks,gap=head(j,[K(i,1000) for i in eta],P,H,K(9,10),lp)
    stats=boxes(tree,j,eta,P)
    return stats,checks,gap,cases,modes(H,K(11,10))

def verify(row,branch):
    tree,lp,w,den,I,Y=row
    assert len(w)==6 and len(I)==118 and len(Y)==913 and den>0
    assert all(type(i) is int for i in [den,*I,*Y])
    assert all(len(p)==2 and all(type(i) is int and i>0 for i in p) for p in w)
    assert 0<=I[0]<=I[-1]<len(Y) and I==sorted(set(I))
    a=[K(*p) for p in w]
    y=[v if i in I else v*den for i,v in enumerate(Y)]
    g,h=raw(a,branch)
    assert len(y)==len(g),(len(y),len(g))
    pd(y,h)
    V={}
    for r,c in zip(g,y,strict=True):
        for k,u in r.items():V[k]=V.get(k,0)+u*c
    assert len(V)==len(I) and not any(V.values())
    return len(y),len(h),sum(h),len(V)

def read(row):
    from verifydisk56 import check
    check()
    tree,lp,w,terminal=row
    assert len(terminal)==3
    return [verify([tree,lp,w,*r],i) for i,r in enumerate(terminal)],bound(tree,lp,w)

def source():
    with gzip.open(Path(__file__).with_name('all56.json.gz')) as f:return json.load(f)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print('direct',read(source()))
