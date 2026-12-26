"""Exact arithmetic for the 70-orbital induction, verify."""
from fractions import Fraction as K
from pathlib import Path
from functools import cache
from math import comb,prod
import gzip,json
from closeparams70 import triples,thresholds,eta70,prefix70,params,counts,ranges,floors
from verifyfour66 import factors
from verifytwelve28 import C,Row,one,cap,pd
def prefix_move(j,a,c,q):
    dest=sorted(t+q*((i==c)-(i==a)) for i,t in enumerate(j))
    return (dest[2],-dest[0])>=(j[2],-j[0])

def settings(r):
    assert 0<=r<len(triples)
    P,loss,x=thresholds[r]
    prices,rank=counts[r]
    j=triples[r]
    H=sum(K(t*(36-t),105)for t in j)-K(loss,1000)
    return j,K(P,1000),H,K(x,100),prices,rank

def raw(r,caps,top,edge,case=0,polarized=True):
    Hmax=6
    index=r
    r,k,l=triples[index]
    j=(r,k,l)
    b=[2*t for t in j]
    m=sum(j)
    N=2*m
    limits,ulim=caps[:3],caps[3:]

    deg=min(b[2],N-b[2])
    def owntrace(t):
        if polarized and index==31:return T(1,1,t)
        i=min(t,deg-t)
        return Row({(2,2,i):K(1)}) if i else one

    @cache
    def T(s,t,h):
        s,t=sorted((s,t))
        # The two equal forms have identical reductions of every order.
        if polarized and index==30:s,t=(0 if v==1 else v for v in (s,t))
        if polarized and index==31:s,t=(1 if v==2 else v for v in (s,t))
        if h>min(b[s],b[t]):return Row()
        if s==t==2:
            if deg<b[2]:
                return sum(owntrace(i)*C(N-2*deg,h-i) for i in range(min(deg,h)+1))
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
    trial=comb(r+k,r)*C(m-k,r)/C(m,r)
    f=trial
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
    if r==k:rows.append(T(0,1,2*r)-one)
    if k==l:rows.append(T(1,2,2*k)-one)
    for s,t in [(0,1),(0,2),(1,2)]:
        for i in range(b[s]+1):
            rows.extend([w(s,t,i),Q(s,t,i)])
    if case>=6:
        extra=one*(-K(floors[index][case-6][1],1000 if index in (12,17,22,23,24,26,27,28,29,30,31) else 10))
        for i,weight in enumerate((10,10,19) if index==30 else (1,1,1) if index==31 else (1,2,5) if index==28 else (2,3,8) if index in (27,29) else (1,2,6) if index==26 else (4,7,21) if index==22 else (1,1,5 if index in (17,23) else 2)):
            s,t=[h for h in range(3) if h!=i]
            a0,a1=b[s],b[t]
            k1=factors(a0,a1)[2]
            def part(h):return w(s,t,h)*C(a0+a1-2*h,a0-h)/f
            extra+=weight*(part(4)+(part(2)+part(1)*(a0+a1-2)*k1*k1)*(K((47,47,32)[i] if index==30 else 50 if index==31 else (25 if i==2 else 50) if index in (27,28) else 34 if index in (22,23,26,29) else 31,100) if index in (12,17,22,23,24,26,27,28,29,30,31) else K(1,4)))
        rows.append(extra)
    for s,t in [(0,1),(0,2),(1,0),(1,2),(2,0),(2,1)]:
        for h in range(4,Hmax+1,2):
            if not prefix_move(j,s,t,h//2):continue
            moved=j[s]-h//2
            a=3-s-t
            ratio=C(moved+j[a],moved)*C(m-j[a],moved)/C(m,moved)/trial
            for i in range(3):
                hole=sum(T(t,i,u)*((-1)**u*C(b[i]-u,h-u)) for u in range(h+1))
                rows.append(hole*ratio-T(s,i,h))
    for i in range(2):
        if 2*j[i]>(15 if index<4 else 16):continue
        a=j[i]
        rows.append(one*(C(2*a,a)*C(m-a,a)/C(m,a))-S(i,i,0))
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
            if not prefix_move(j,u,a,1):continue
            ratio=K(j[u]*(m-j[u]+1),(q+1)*(m-q))
            sub(lambda i,l:D(a,i,l)*ratio-L3(i,l,u+1))

    if params[index]:
        case=min(case,5)
        ceiling,limits2,mixed,(A,c),par=params[index]
        vb,rb=limits2[-2:]
        xs,ys=par[:3],par[3:6]
        d,q=[K(t,100000)for t in par[6:]]
        if case<3:
            added=T(case,case,2)-one*limits2[case]
        else:
            h=K(11,100)
            first=sum(C(p,2)for p in b)/3
            second=sum(T(i,l,2)for i in range(3)for l in range(3))/9
            third=sum(L3(i,l,a)for i in (1,2,3)for l in (1,2,3)for a in (1,2,3))/27
            V=second-one*(2*h*first-C(N,2)*h*h)
            R=K(ceiling,100)*V-third+2*h*second-one*(h*h*first)
            if case==3:added=V-vb*one
            if case==4:added=R-rb*one
            if case==5:
                weights=[K(1,3)/(1-K(p-2,66)) for p in b]
                theta=sum(M(i,l,3)*weights[i]*weights[l] for i in range(3) for l in range(3))
                var=sum((T(i,l,1)-one*K(b[i]*b[l],N))*((b[i]-20)*(b[l]-20))
                        for i in range(3) for l in range(3))
                affine=one*A+R*K(c,100)
                added=theta*(d+q)+affine*(9/(4*d))+K(vb,4*67**2)*var/q
                for i,p in enumerate(b):
                    s,t=[k for k in range(3) if k!=i]
                    x,y=K(xs[i],100000),K(ys[i],100000)
                    c=weights[i]/y
                    ell=66-p
                    fee=3*ell*c*c/4
                    added+=theta*(6*mixed[i]*c*c/(4*fee*(ell+1)))
                    l=C(b[s],2)+C(b[t],2)
                    cross=sum(T(s,t,h)*((-1)**h*comb(h,2)) for h in range(2,b[s]+1))
                    e=(S(t,s,2)+S(s,t,2)+2*cross)/f/4-(F-one*f)*(l*l/(4*C(N-p,2)*f))
                    e-=x*l*one+y*sum(gram(a,h) for a in (s+1,t+1) for h in (1,2,3))/3
                    e+=x*x*D(i,0,0)+2*x*y*sum(D(i,0,h) for h in (1,2,3))/3
                    e+=y*y*sum(D(i,h,l) for h in (1,2,3) for l in (1,2,3))/9
                    lhs=sum(weights[k]*(M(k,s,3)+M(k,t,3)+(3*x-K(1,2))*M(k,i,3)) for k in range(3))
                    added+=fee*e-c*lhs
        block(1,lambda i,l:added)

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

def branches(index,d,tree):
    assert 0<=index<len(triples) and 1<=d<=4
    j=triples[index]
    n=35-d
    paired=C(j[0]+j[1],j[0])*C(35-j[1],j[0])/C(35,j[0])
    P=K(thresholds[index][0],1000)
    eta=[K(e,1000) for e in eta70[index]]
    # Entries are (slot, outside count, primitive degree, raising index).
    L=[(i,v,l,(2*k-v-l)//2)for i,k in enumerate(j)for v in range(2*d+1)
       for l in range(v%2,min(2*k-v,2*n-2*k+v)+1,2)]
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
                sq=Z**2*gamma*ext/(paired*C(n-l,r)*C(n-p,a)*C(n-q,b))
                terms.append((h,k,sq))
        bound=1 if l else grid(max(a[2]for a in terms),10000)
        initial.append((0,bound))
        parts.append([(h,k,grid(z,10**14)) for h,k,z in terms])
    assert len(tests)==3*(2*d+1)
    moves=[(a,b,q) for q in [1,2] for a in range(3)for b in range(3)
           if a!=b and prefix_move(j,a,b,q)]
    cap=K(prefix70[index][d],100)
    leaves=0;slack=cap
    def leaf(H,raw,y):
        nonlocal leaves,slack
        off=10+len(moves)
        assert len(raw)==off+3*len(tests)+40*(d in (2,3)) and len(y)==len(L)
        assert all(type(t)is int for t in raw+y) and min(raw[4:])>=0 and min(y)>0
        f=[K(v,10**11) for v in raw]
        cost=sum(f[:3])+2*d*f[3]+sum(f[4:10:2])*P+sum(x*x*z for x,z in zip(eta,f[5:10:2]))
        diag=[]
        for i,v,l,z in L:
            t=n-l-z
            val=f[i]+v*f[3]-z*(t+1)
            beta=C(n,z)/C(35,j[i]) if not l else 0
            if not l:
                val+=beta*(sum(f[4:10:2]) if v in (0,2*d) else sum(f[4+2*t0]for t0 in range(3)if t0==i or (index in (12,23) and max(t0,i)<2) or (index in (24,28) and min(t0,i)>0)) if v==2 else 0)
                if v in (0,2,2*d):val+=beta*f[5+2*i]
            for fee,(a,c,q) in zip(f[10:off],moves,strict=True):
                ratio=C(j[a],q)*C(35-j[a]+q,q)/(C(j[c]+q,q)*C(35-j[c],q))
                val+=fee*((i==a)*C(z,q)*C(t+q,q)-(i==c)*ratio*C(t,q)*C(z+q,q))/C(n,q)
            diag.append(val)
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
                return k,C(n,j[i]-u//2)/C(35,j[i]),H[s]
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
                    return num**2/(paired*C(n,r)*C(n,h)*C(n,k)*loc(s,0)[1]*loc(t,2)[1])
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


def modes(H,x,tau):
    monotone(tau,x)
    first=direction(tau,(H+x)/2)
    second=direction(tau,x)
    def gap(s,h,two=False):
        t=H+(s-1)*x+h
        v=t+K(s,3)
        cost=3*first+second if two else s*s*second
        return 3*t*t/35+3*v*v/70-t-K(s,9)-s*(t+v)/35-(cost-K(s*s,35))/4
    c=gap(3,0)
    a=(gap(4,0)-gap(2,0))/2
    b=(gap(3,1)-gap(3,-1))/2
    d,e=gap(4,0)-a-c,gap(3,1)-b-c
    g=gap(4,1)-c-a-b-d-e
    value=gap(2,0,True)
    slope=(gap(2,1,True)-gap(2,-1,True))/2
    assert min(c,a,b,d,e,g,value,slope)>0,(c,a,b,d,e,g,value,slope)
    return value,slope,c,a,b,d,e,g

def head(j,eta,P,H,tau,lp,memo):
    assert len(lp)==(20 if j in ((9,9,17),(9,10,16),(9,11,15),(10,10,15),(7,14,14),(9,12,14),(10,11,14),(9,13,13),(10,12,13)) else 7)
    v=[i*up(H*direction(tau,H)) for i in range(36)]
    count=0;stats=[]
    for d,row in enumerate(lp):
        if d in prefix70[triples.index(j)]:
            if d not in memo:memo[d]=branches(triples.index(j),d,row)
            cap,st=memo[d]
            v[35-d]=min(v[35-d],up(cap))
            stats.append(st)
            continue
        assert all(type(z) is int for z in row)
        n=35-d
        fees=[K(z,10**9) for z in row]
        assert min(fees[4:])>=0
        moves=[(a,b,q) for q in [1,2] for a in range(3) for b in range(3)
               if a!=b and prefix_move(j,a,b,q)]
        assert len(row)==10+len(moves)
        for i,k in enumerate(j):
            for w in range(2*d+1):
                for b in range(w%2,min(2*k-w,2*n-2*k+w)+1,2):
                    z=(2*k-w-b)//2
                    t=n-b-z
                    assert min(t,z)>=0
                    cost=fees[i]+fees[3]*w
                    beta=C(n,z)/C(35,k) if not b else 0
                    if not b:
                        cost+=beta*(sum(fees[4:10:2]) if w in (0,2*d) else sum(fees[4+2*t0]for t0 in range(3)if t0==i or (j in ((9,9,17),(10,10,15)) and max(t0,i)<2) or (j in ((7,14,14),(9,13,13)) and min(t0,i)>0)) if w==2 else 0)
                        if w in (0,2,2*d):cost+=beta*fees[5+2*i]
                    for value,(a,c,q) in zip(fees[10:],moves,strict=True):
                        r=C(j[a],q)*C(35-j[a]+q,q)/(C(j[c]+q,q)*C(35-j[c],q))
                        cost+=value*((i==a)*C(z,q)*C(t+q,q)-(i==c)*r*C(t,q)*C(z+q,q))/C(n,q)
                    assert cost>=z*(1+t),(i,w,b,d,cost-z*(1+t))
                    count+=1
        upper=sum(fees[:3])+2*d*fees[3]+P*sum(fees[4:10:2])
        upper+=sum(e*e*f for e,f in zip(eta,fees[5:10:2],strict=True))
        v[n]=min(v[n],up(upper/3))
    for i in range(34,0,-1):v[i]=min(v[i],v[i+1])
    rates=[]
    for i in range(35):
        rates.append((v[i+1]-v[i],1))
        while len(rates)>1 and rates[-2][0]<rates[-1][0]:
            b,m=rates.pop()
            a,n=rates.pop()
            rates.append(((a*n+b*m)/(n+m),n+m))
    z=[q for q,r in rates for _ in range(r)]
    assert min(z)>=0 and z==sorted(z,reverse=True)
    assert all(sum(z[:i])>=v[i] for i in range(36))
    gap=H-sum(u*u for u in z)
    assert gap>0
    return (count,stats),gap

def bound(r,v,tree,lp,w):
    j,P,H,x,_,_=settings(r)
    tau=1-K(2,36-j[0])
    assert len(v)==4 and all(e%10**6==0 for e in v[1:])
    eta=[t//10**6 for t in v[1:]]
    assert tuple(eta)==eta70[r]
    _,cases=parameters(*j,v,w)
    memo={}
    checks,gap=head(j,[K(i,1000) for i in eta],P,H,tau,lp,memo)
    return boxes(tree,j,eta,P),checks,gap,cases,modes(H,x,tau)

def verify(r,w,den,I,Y,case=0):
    j,P,H,x,prices,rank=settings(r)
    assert len(w)==6 and len(I)==rank and len(Y)==prices+int(case>=6) and 0<=case<nrecords(r) and den>0
    assert all(type(i) is int for i in [den,*I,*Y])
    assert all(len(p)==2 and all(type(i) is int and i>0 for i in p) for p in w)
    assert 0<=I[0]<=I[-1]<len(Y) and I==sorted(set(I))
    a=[K(*p) for p in w]
    y=[v if i in I else v*den for i,v in enumerate(Y)]
    if case>=5:
        up0,x0=ranges[r][case-5]
        if up0:H=K(up0,1000 if r in (12,17,22,23,24,26,27,28,29,30,31) else 100)
        x=K(x0,100)
    g,h=raw(r,a,H,x,case)
    assert len(y)==len(g),(len(y),len(g))
    pd(y,h)
    V={}
    for r,c in zip(g,y,strict=True):
        for k,u in r.items():V[k]=V.get(k,0)+u*c
    assert len(V)==len(I) and not any(V.values()),(len(V),len(I),sum(bool(x) for x in V.values()))
    return len(y),len(h),sum(h),len(V)


def nrecords(i):return 5*bool(params[i])+len(ranges[i])
def source():
    from closeparams70 import read_all
    return read_all()
def run(i,row):
    v,t,lp,w,recs=row
    assert len(recs)==nrecords(i)
    print(i,'spectral',bound(i,v,t,lp,w),flush=True)
    from verifycostlast70 import scalar
    scalar(i,w)
    print(i,'records',[verify(i,w,*z,k)for k,z in enumerate(recs)],flush=True)
def main():
    data=source()
    assert len(data)==len(triples)
    for i,row in enumerate(data):
        if i>=30:run(i,row)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    main()
