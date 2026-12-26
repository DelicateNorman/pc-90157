"""Raw-trace checks at 66 orbitals. Use Python 3.10+ with assertions enabled."""
from fractions import Fraction as K
from pathlib import Path
from functools import cache
from math import comb,prod
import gzip,json
from sharptables66 import triples,thresholds,params,counts
from verifytwelve28 import C,Row,one,cap,pd
def factor(j):
    return K(100000+{(9,10,14):1500,(9,11,13):500,(10,10,13):3000,(10,11,12):350}.get(tuple(j),0),100000)

def scale(j,donor,recipient,step):
    dest=sorted(t+step*((i==recipient)-(i==donor)) for i,t in enumerate(j))
    return K(1) if tuple(dest)==j else factor(dest)

def settings(r):
    assert r==19 and triples[r]==(10,11,12)
    P,loss,x=thresholds[r]
    prices,rank=counts[r]
    j=triples[r]
    H=sum(K(t*(34-t),99)for t in j)-K(loss,1000)
    return j,K(P,1000),H,K(x,100),prices,rank

def raw(r,caps,top,edge,case=0):
    Hmax=6
    index=r
    r,k,l=triples[index]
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
    for s,t in [(0,1),(0,2),(1,0),(1,2),(2,0),(2,1)]:
        for h in range(4,Hmax+1,2):
            moved=j[s]-h//2
            a=3-s-t
            ratio=C(moved+j[a],moved)*C(m-j[a],moved)/C(m,moved)/trial*scale(j,s,t,h//2)
            for i in range(3):
                hole=sum(T(t,i,u)*((-1)**u*C(b[i]-u,h-u)) for u in range(h+1))
                rows.append(hole*ratio-T(s,i,h))
    rows.append(one*(trial*factor(j))-F)
    for i,a in enumerate(j):
        cap=C(2*a,a)*C(m-a,a)/C(m,a)*factor(sorted((a,a,m-2*a)))
        rows.append(one*cap-S(i,i,0))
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
            ratio=K(j[u]*(m-j[u]+1),(q+1)*(m-q))*scale(j,u,a,1)
            sub(lambda i,l:D(a,i,l)*ratio-L3(i,l,u+1))

    levels=params[index]
    level,which=divmod(case,5)
    todo=[]
    if level:todo.append((level-1,5))
    if level<len(levels):todo.append((level,which))
    for stage,case in todo:
        ceiling,limits2,mixed,aff,par,_=levels[stage]
        S0,sv,sr=aff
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
                weights=[K(1,3)/(1-K(p-2,62)) for p in b]
                theta=sum(M(i,l,3)*weights[i]*weights[l] for i in range(3) for l in range(3))
                var=sum((T(i,l,1)-one*K(b[i]*b[l],N))*((b[i]-20)*(b[l]-20))
                        for i in range(3) for l in range(3))
                affine=S0*one+K(sv,1000)*(V-vb*one)+K(sr,1000)*(R-rb*one)
                affine-=((12*K(ceiling-11,100)-36)*V-12*R)*K(2,33)
                if stage==3:
                    affine=one*15+R*K(27,10)
                added=theta*(d+q)+affine*(9/(4*d))+K(vb,4*63**2)*var/q
                for i,p in enumerate(b):
                    s,t=[k for k in range(3) if k!=i]
                    x,y=K(xs[i],100000),K(ys[i],100000)
                    c=weights[i]/y
                    ell=62-p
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

def verify(r,w,den,I,Y,case=0):
    j,P,H,x,prices,rank=settings(r)
    assert len(w)==6 and len(I)==rank and len(Y)==prices+int(5<=case<5*len(params[r])) and 0<=case<(5*len(params[r])+1) and den>0
    assert all(type(i) is int for i in [den,*I,*Y])
    assert all(len(p)==2 and all(type(i) is int and i>0 for i in p) for p in w)
    assert 0<=I[0]<=I[-1]<len(Y) and I==sorted(set(I))
    a=[K(*p) for p in w]
    y=[v if i in I else v*den for i,v in enumerate(Y)]
    g,h=raw(r,a,H,x,case)
    assert len(y)==len(g),(len(y),len(g))
    pd(y,h)
    V={}
    for r,c in zip(g,y,strict=True):
        for k,u in r.items():V[k]=V.get(k,0)+u*c
    assert len(V)==len(I) and not any(V.values())
    return len(y),len(h),sum(h),len(V)


def top_check():
    from verifyaffine66 import purity,bound
    for t,(k,lim,mix,_,z,_) in enumerate(params[19]):
        assert len(lim)==5 and len(mix)==3 and len(z)==8 and min(z+lim+mix)>0
        for p,V,m in zip((20,22,24),lim[:3],mix,strict=True):
            assert V*purity(p+1)<m*m
            for j in range(4):
                assert (3-j)*(64-p-j)<=62-p+K(2,63-p)*comb(3-j,2)*comb(65-p-j,2)
        print('interval bounds',t,bound(19,t,table=params))
    k,lim,_,aff,_,scalar=params[19][3]
    assert (k,lim[3:],aff,scalar)==(704,[55,38],[261,3736,1399],[36,3396,238,1152,3382])
    assert thresholds[19]==(344,614,106)
    K0=K('7.04')
    assert 261-K('3.736')*55-K('1.399')*38<15
    a=K('3.736')-K(2,33)*(12*(K0-K('.11'))-36)
    assert 0<a and a/(K0-K('5.5'))+K('1.399')+K(24,33)<K('2.7')
    L=65*K('.11')**2+K(23,3)*K('.14')
    assert K(38)/(K('5.5')-K('1.06'))*K('.03382')<L
    def G(z):return (K(1,3)+K(11,12)*z)/(K(1,2)-z+K(17,4)*z*z)
    for i in range(1540):
        t=K(5500+i,1000)
        z=t+K(1,1000)
        w=(z-K('.11'))**2
        r=(K0-z)*(t-K('.11'))**2
        if r>38:continue
        d=t-K('1.06')
        assert 2*(G(t)-K(1,33))*w*w<15+K('2.7')*r
        assert ((4*G(t)*w+2*L)/d+
                2*(38-r)*(K('.00014')/d**2+K('.00476')/d+K('.01152')))<K('2.7')
    print('top-mode intervals',1540)

def main():
    from verifyall66 import bound,source
    v,t,lp,w,_=source()[19]
    print('inherited bounds',bound(19,v,t,lp,w))
    assert len(params[19])==4
    top_check()
    with gzip.open(Path(__file__).with_name('sharp66.json.gz')) as f:
        records=json.load(f)
    assert len(records)==21
    items=[verify(19,w,*rec,i)for i,rec in enumerate(records)]
    print(items)
    print('records and positive pivots',len(items),sum(x[2] for x in items))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    main()
