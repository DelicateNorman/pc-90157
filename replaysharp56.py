"""Independent transfer comparison for 8,9,11."""
from functools import cache
from itertools import combinations,groupby
from math import comb as C,prod,isqrt
from pathlib import Path
from fractions import Fraction as Q
import gzip,json
from replaytwelve28 import R,choose,Sum,unit,test_signs

def alternate(caps):
    last=6
    r0,k,m=8,9,28
    c=(r0,k,m-17)
    n=m*2
    b=tuple(x*2 for x in c)

    short=b

    @cache
    def sw(i,s):
        assert not s%2 and 0<=s<=short[i]
        if not s:return unit-sum(sw(i,u) for u in range(2,short[i]+1,2))
        return Sum({(i,s):1})

    @cache
    def z(i,h):
        t=short[i]
        return sum(sw(i,s)*sum((-1)**p*C(t-s,p)**2*C(s,h-p) for p in range(h+1))
                   for s in range(0,t+1,2))

    @cache
    def W(i,j,s):
        i,j=sorted((i,j))
        assert i!=j
        if s==0:return unit-sum(W(i,j,t) for t in range(1,b[i]+1))
        return Sum({(i,j,s):1})

    @cache
    def T(i,j,h):
        i,j=sorted((i,j))
        if i==j:
            if short[i]==b[i]:return z(i,h)
            return sum(z(i,d)*C(b[i]-short[i],h-d) for d in range(h+1))
        return sum(W(i,j,s)*sum((-1)**t*C(b[i]-s,t)*C(b[j]-s,t)*C(s,h-t)
                               for t in range(h+1)) for s in range(b[i]+1))

    @cache
    def transfer(i,j,h,cross=False):
        # Remove h from i; cross uses both removals.
        a,d=b[i],b[j]
        if i==j:
            return sum(T(i,j,s)*((-1)**s*C(s if cross else a-s,h)) for s in range(a-h+1))
        return sum(W(i,j,s)*(C(a-s,h-s)*C(a+d-s-h,a-s if cross else d-s)
                              *((-1)**s if cross else 1)) for s in range(min(h,d)+1))

    def Q(i,j,h):
        return sum(T(i,j,s)*R((-1)**(s-h)*C(s,h)**2,C(n-b[i]-b[j]+s+h+1,s-h))
                   for s in range(h,b[i]+1))

    @cache
    def M(i,j,h):
        return sum(T(i,j,h-s)*R((-1)**s*C(b[i]-h+s,s)*C(b[j]-h+s,s),
                               C(n-2*h+s+1,s)) for s in range(h+1))

    def phi(*parts):
        a,b0,d=sorted(parts)
        return R(C(m-b0,a)*C(m-d,a),C(m,a))
    f=phi(*c)*R(1,1)
    F=transfer(1,0,0)
    gap=F-unit*f

    def upper(i,j,h,x,y):
        return transfer(i,j,h)*(x*x)+transfer(j,i,h)*(y*y)+transfer(i,j,h,True)*(2*x*y)

    def gram(a,h,x,y,z):
        i,j=sorted(set(range(3))-{a})
        p=m-c[a]
        d=C(2*p,h)
        q=x*C(b[i],h)+y*C(b[j],h)
        g=upper(i,j,h,x,y)
        value=(g-F*R(q*q,d))*R(1,f)+unit*R((q+z*d)**2,d)
        charge=phi(h//2,c[a],p-h//2)
        if h==2:charge=caps[a]
        purity=sum(T(a,a,s)*choose(n-2*b[a],h-s) for s in range(h+1))
        cost=T(i,i,h)*(x*x)+T(j,j,h)*(y*y)+T(i,j,h)*(2*x*y)+purity*(z*z)
        cost+=transfer(i,a,b[i]-h)*(2*z*x)+transfer(j,a,b[j]-h)*(2*z*y)
        return value-cost*R(1,charge)

    def gram2(a,x,y):
        i,j=sorted(set(range(3))-{a})
        z=-R(x*c[i]*(c[i]-1)+y*c[j]*(c[j]-1),(m-c[a])*(m-c[a]-1))
        return gram(a,2,x,y,z)

    def move(i,j,h):
        parts=list(c)
        parts[i]-=h//2
        parts[j]+=h//2
        x,y,z=sorted(parts)
        if (x,y,z)==c:return R(1)
        if x+y>16 and (x,y,z) not in [(6,11,11),(7,10,11)]:return None
        return phi(*parts)/f

    for i in range(3):yield 0,[sum(T(i,z,1) for z in range(3))-unit*b[i]]
    for i in (0,1):yield 0,[transfer(i,2,0)-F]
    yield 1,[gap]
    yield 1,[unit]
    for i,j in combinations(range(3),2):
        for h in range(b[i]+1):
            yield 1,[W(i,j,h)]
            yield 1,[Q(i,j,h)]

    for i in range(3):
        for to in range(3):
            if to==i:continue
            for h in range(4,last+1,2):
                factor=move(i,to,h)
                if not factor:continue
                for t in range(3):
                    yield 1,[transfer(t,to,b[t]-h)*factor-T(i,t,h)]

    if r0<=8:yield 1,[unit*phi(r0,r0,m-2*r0)-transfer(0,0,0)]
    for i,t in enumerate(short):
        for s in range(0,t+1,2):yield 1,[sw(i,s)]
    for h in range(b[1]+1,short[2]+1):
        t=short[2]
        yield 1,[sum(z(2,h-s)*R((-1)**s*C(t-h+s,s)**2,C(n-2*h+s+1,s)) for s in range(h+1))]

    def quad(dim,g):
        def ev(*indices):
            return g(*[indices.count(i) for i in range(dim)])
        diag=[ev(i) for i in range(dim)]
        return dim,[diag[i] if i==j else ev(i,j)-diag[i]-diag[j]
                    for i in range(dim) for j in range(i+1)]

    for h in range(1,b[1]+1):
        ix=[i for i in range(3) if short[i]>=h and (i<2 or h>1)]
        yield len(ix),[M(i,j,h)*(1+(i!=j)) for i in ix for j in ix if i>=j]
    for a in range(3):
        yield quad(2,lambda *x:gram2(a,*x))
        for h in range(4,1+last,2):yield quad(3,lambda *v:gram(a,h,*v))

    # Cubics in I, the three U's and the first two D's.
    # For traces of order two use the split contraction and the lift.
    @cache
    def inner(i,j):
        if j<i:return inner(j,i)
        if i==0:
            if j==0:return unit*C(n,2)
            if j<=3:return unit*C(b[j-1],2)
            return unit*C(n-b[j-4],2)
        if j<=3:return T(i-1,j-1,2)
        if i<=3:return transfer(i-1,j-4,b[i-1]-2)
        s,t=i-4,j-4
        # Normal order both complements: D=I+U-lift(rho).
        v=C(n,2)+C(b[s],2)+C(b[t],2)-(n-1)*(b[s]+b[t])+b[s]*b[t]
        return unit*v+T(s,t,2)+T(s,t,1)*(n-b[s]-b[t])

    @cache
    def tr(i,j,h):
        p,q,r=sorted((i,j,h))
        return inner(q,r) if not p else Sum({('c',p,q,r):1})

    def times(x,y):
        return sum(tr(i,j,0)*(u*v) for i,u in x.items() for j,v in y.items())

    # Sum as sparse vectors (not matrix products).
    e,*u=[Sum({i:1}) for i in range(4)]
    d=[Sum({4:1}),Sum({5:1})]
    d.append(e+sum(u)-sum(d))
    H=[(e+u[a]-d[a])*R(1,2) for a in range(3)]

    def P(v):
        coeff=sum(x*R(q*(q-1),m*(m-1)) for x,q in zip(v[1:4],c,strict=True))
        coeff+=R(c[0]*v[4]+c[1]*v[5],m)
        return sum((w*x for w,x in zip([e,*u,H[0],H[1]],v,strict=True) if x),e*(-coeff))

    def sandwich(v,L):
        return sum(tr(i,j,h)*(x*y*z)
                   for i,x in v.items() if x for j,y in v.items() if y
                   for h,z in L.items() if z) or Sum()

    for a in range(3):
        i,j=sorted(set(range(3))-{a})
        def joint(x,y,*v):
            t=P(v)-e*R(x*C(c[i],2)+y*C(c[j],2),C(m-c[a],2))
            q=C(b[i],2)*x+C(b[j],2)*y
            norm=upper(i,j,2,x,y)-gap*R(q*q,C(n-b[a],2))
            return norm*R(1,f)+times(t,u[i]*x+u[j]*y)*2+sandwich(t,d[a])
        yield quad(8,joint)
        ops=[u[a],e*caps[a]-d[a],e*caps[a+3]-u[a],
             H[a]*(m+1-c[a])-u[a],(e-H[a])*(c[a]+1)-d[a]]
        for v in (i,j):
            r=move(v,a,2)
            if r:ops.append(d[a]*r-u[v])
        for op in ops:yield quad(6,lambda *v:sandwich(P(v),op))


    avg=sum(u)*R(1,3)
    top=sum(R(t*(29-t),84) for t in c)-R(1229,2000)
    edge=R(543,500)
    p=sum(R(t*(t-1),3*m*(m-1)) for t in c)
    def compare(*v):
        return sandwich(sum((q*z for q,z in zip(v,[e,*u,*H[:2]])),Sum()),e*top-avg)
    yield quad(6,compare)
    yield 1,[unit*((top-p)**2*(top-edge)+p*p*edge*C(n,2)
                   -(2*edge*p+p*p)*R(sum(C(t,2) for t in b),3))
             +times(avg,avg)*(edge+2*p)-sandwich(avg,avg)]

def validate(r0,m,v,w):
    s,*eta=map(lambda t:R(t,10**9),v)
    j=[r0,17-r0,m-17]
    o=[R(q,m-q) for q in j]
    z=[R(q*(q-1),(m-q)*(m-q-1)) for q in j]
    assert R(1,2)<s<1 and (2*s-1)**2>1-8*prod(o)
    assert s*s>z[0]*z[1]
    assert s*(s*s-z[0]*z[1])>z[2]*(s*(z[0]+z[1])+2*z[0]*z[1])
    for i,q in enumerate(j):
        a=eta[i]
        p=(3*s-(2-s)*a)
        u=4*(2-s)**2
        assert a<1 and p>0 and a*u>p*p
        assert ((a*u-p*p)/(u-p*p))**2>o[i-1]*o[i-2]
        for b,h in ((q,i),(m-q,i+3)):
            n=m-b
            d=R(*w[h])
            assert 1<d<=R((b+1)*n,m)
            if d==R((b+1)*n,m):continue
            slope=((b+1)*n-m+m*a*a)/d
            # Maximize each occupation parabola on its own interval, by cases.
            x2=b*(1-d/R(b+1))
            y2=R(n,n-1)*(n-d)
            removal=(slope>=4*y2 and slope*y2<n*n)
            if 4*(b+1)**2*x2<=slope*b*b:
                creation=slope*x2<b*b
            else:
                creation=1+slope*R(b,4*(b+1))<=d
            assert removal or creation



def component_limits():
    # Start on the first feasible primitive and advance by successive ratios.
    from itertools import permutations
    least=1
    count=0
    for i,j,k in permutations((8,9,11)):
        for out in (0,2):
            r=i-out//2
            for u in range(5-out):
                v=4-u-out
                b=u%2
                s,t=j-(u+b)//2,k-(v+b)//2
                num=C(r+s,r)*C(26-b-s,r)*C(26-b,r)
                q=R(num*C(28,8),C(26-b,r)*C(26,r)*C(17,8)*C(19,8))
                # f_{26-b}(r,s) times C(26-b,r) / C(26,r) / f_{28}.
                assert q<R(16,25)
                while True:
                    count+=1
                    least=min(least,R(16,25)-q)
                    if out:
                        scale=R(16,25)
                        if not b:
                            a=j if u else k
                            lim=R(196,25)*R(i*(28-i)*a*(28-a),(28*27)**2)
                        else:lim=R(91,200)**2 if b%2 else R(7,20)**2
                        assert scale*q<lim
                    if not min(s,t):break
                    ratio=R(s*t,(26-b-s)*(26-b-t))
                    assert 0<ratio<1
                    q*=ratio
                    b+=2;s-=1;t-=1
    return count,least

def eliminate(A):
    # Lower bounds on the upper triangle of a Z-matrix, fixed-point scale.
    n=len(A)
    for k in range(n):
        pivot=A[k][k]
        assert pivot>0
        idx=[i for i in range(k+1,n) if A[k][i]]
        for a,i in enumerate(idx):
            assert A[k][i]<0
            for h in idx[a:]:
                A[i][h]-=(A[k][i]*A[k][h]+pivot-1)//pivot
    return n

def sector(d,tree):
    ks=[8,9,11]
    n=28-d
    target=R([0,15522,15114,14351,13432][d],100)
    def value(k):return R(C(28-k[1],k[0])*C(28-k[2],k[0]),C(28,k[0]))
    states=[]
    for i,k in enumerate(ks):
        for w in range(2*d+1):
            for r in range((2*k-w)//2,-1,-1):
                b=2*k-w-2*r
                if b+r<=n:states.append((i,w,b,r))
    N=len(states)
    base=[p for p,s in enumerate(states) if s[2]<=1]
    terms={k:[] for k in base}
    root=[]
    def up1(x,D):
        a=isqrt(int(x*D*D))+1
        assert (a-1)**2<=x*D*D<a*a
        return R(a,D)
    # Enumerate the other two positions in increasing order and project
    # their products onto the two lowest primitive degrees.
    for k in base:
        i,w,l,r=states[k]
        s,t=[a for a in range(3) if a!=i]
        maximum=R(0)
        for h,(a,u,x,p) in enumerate(states):
            if a!=s:continue
            for z,(c,v,y,q) in enumerate(states):
                if c!=t or u+v+w!=2*d:continue
                if not (x==y if l==0 else x in (y-1,y+1)):continue
                top=n-(r+p+q)
                assert top==max(x,y)
                large=u if x>y else v
                cost=top if l and (top!=2 or large not in (0,2*d)) else 1
                num=C(r+p+q,r)*C(p+q,q)
                if min(w,u,v)>1:
                    assert min(w,u,v)==2
                    pairs=d-(any(a%2 for a in (w,u,v)))
                    cost*=R(2*(pairs-1),pairs)
                sq=R(num*num,C(n-x,p)*C(n-y,q)*C(n-l,r))*cost/value(ks)
                maximum=max(maximum,sq)
                terms[k].append((h,z,up1(sq,10**14)))
        root.append([R(0),R(1) if l else up1(maximum,10000)])
    moves=[]
    for q in (1,2):
        for s,t in [(0,1),(0,2),(1,0),(1,2),(2,0),(2,1)]:
            w=ks.copy();w[s]-=q;w[t]+=q
            if max(w)<11:continue
            assert sum(sorted(w)[:2])<=16 or sorted(w) in [[6,11,11],[7,10,11],ks]
            moves.append((s,t,q,value(w)/value(ks)))
    assert len(moves)==9
    todo=[root]
    leaves=pivots=0
    diff=target
    for record in tree:
        assert todo and len(record)==2
        box=todo.pop()
        i,t=record
        if type(i)==int:
            assert type(t)==int and 0<=i<len(box)
            cut=R(t,10000)
            a,b=box[i]
            assert a<cut<b
            for u in ([cut,b],[a,cut]):todo.append(box[:i]+[u]+box[i+1:])
            continue
        assert all(type(a)==int for a in i+t) and min(i[4:])>=0 and min(t)>0
        assert len(t)==N and len(i)==19+(d==2)+3*len(box)+40*int(d==3)
        F=[R(y,10**11)for y in i]
        P=R(37,100)
        eta=[R(x,1000)for x in (595,560,504)]
        cost=sum(F[:3])+2*d*F[3]+sum(F[4+2*i]*P+F[5+2*i]*eta[i]**2 for i in range(3))
        if d==2:cost+=F[19]*P*6*R(14,5)
        diag=[]
        for a,w,b,z in states:
            h=n-b-z
            y=F[a]+F[3]*w-z*(h+1)
            for rate,(s,c,q,ratio) in zip(F[10:19],moves,strict=True):
                if a==s:y+=rate*R(z*(h+1) if q==1 else z*(h+1)*(z-1)*(h+2)//4,C(n,q))
                if a==c:y-=rate*ratio*R(h*(z+1) if q==1 else h*(z+1)*(h-1)*(z+2)//4,C(n,q))
            if b:
                if d==2:y-=F[19]*[R(7,20),R(91,200),R(7,20),0,0][w]
            else:
                mult=R(C(n,z),C(28,ks[a]))
                for s in range(3):
                    if w in (0,2*d) or (w==2 and a==s):
                        y+=F[4+2*s]*mult
                        if d==2:y+=F[19]*R(28,5)*mult
                if w in (0,2,2*d):y+=F[5+2*a]*mult
                if d==2 and w==2:y+=F[19]
            diag.append(y)
        scale=10**25
        A=[[0]*N for _ in range(N)]
        for idx,k in enumerate(base):
            lo,hi=box[idx]
            s=19+(d==2)+idx*3
            price,rebate,coef=F[s:s+3]
            cost+=price*hi**2-rebate*lo**2-coef*lo*hi
            diag[k]+=price-rebate+coef
            for u,v,y in terms[k]:
                assert u<v
                A[u][v]+=int((-scale*y*coef*(lo+hi))//2)
        if d==3:
            # Rebuild the quadratic terms from the two paired contributions
            # to the degree-four outside projection.
            from math import factorial as fac
            bounds=dict(zip(base,box,strict=True))
            def pos(s,v):return states.index((s,v,0,ks[s]-v//2))
            def beta(s,v):return R(C(n,ks[s]-v//2),C(28,ks[s]))
            def c2(a,s,h):
                p,q,r=ks[a]-2,ks[s],ks[h]-1
                assert p+q+r==25
                return R(fac(25)//fac(p)//fac(q)//fac(r),1)**2/(
                    C(25,p)*C(25,q)*C(25,r)*value(ks)*beta(s,0)*beta(h,2))
            def root(y):
                u,v=isqrt(y.numerator),isqrt(y.denominator)
                assert R(u,v)**2==y
                return R(u,v)
            product=[list(F[-40+4*j:-36+4*j]) for j in range(9)]
            mass=sum(F[-4:])
            aux=[[mass*int(s==t) for t in range(3)] for s in range(3)]
            for i in range(3):
                h,k=[x for x in range(3) if x!=i]
                inv=1/root(c2(i,h,k)*c2(i,k,h))
                aux[h][k]-=mass*inv*c2(i,h,k)
                aux[k][h]-=mass*inv*c2(i,k,h)
                a=pos(i,4)
                diag[a]+=inv*mass
                for u,v,c in terms[a]:
                    if states[u][1]==1 or states[u][2]>=2:
                        assert states[u][2]==states[v][2]>0
                        A[u][v]+=int((-scale*c*bounds[a][1]*inv*mass)//1)
            for i in range(3):
                for j in range(3):
                    u,v=pos(i,0),pos(j,2)
                    b,e=beta(i,0),beta(j,2)
                    x,y=[z*z*b for z in bounds[u]]
                    q,r=[z*z*e for z in bounds[v]]
                    L,U,Y,Z=product[3*i+j]
                    diag[u]+=b*(q*L+r*U-r*Y-q*Z)
                    diag[v]+=e*(x*L+y*U-x*Y-y*Z)
                    cost+=x*q*L+y*r*U-x*r*Y-y*q*Z
                    cost+=max(0,L+U-Y-Z-aux[i][j])
            for h,l in zip([R(37,300),R(3,20),R(17,100),R(37,200)],F[-4:],strict=True):
                assert P>=2*h>=0
                cost+=2*l*h*h*(1-h/P)
                for s in range(3):
                    diag[pos(s,0)]+=l*beta(s,0)*(4*h-3*h*h/P-P)
        assert cost<3*target
        diff=min(diff,target-cost/3)
        for k,z in enumerate(diag):A[k][k]=int(z*scale//1)
        # Recheck the extra data before eliminating independently.
        assert all(sum(A[min(k,h)][max(k,h)]*t[h] for h in range(N))>0 for k in range(N))
        pivots+=eliminate(A)
        leaves+=1
    assert not todo
    return target,(leaves,pivots,sum(len(u)for u in terms.values()),diff)

def active(ks,v,H,P,lp):
    tau=R(19,21)
    def up(t):return R(isqrt(int(t*10**20))+1,10**10)
    cap=up(H*(R(1,3)+tau*H)/(R(1,2)-H+(R(3,2)+3*tau)*H*H))
    S=[i*cap for i in range(29)]
    levels=0;stats=[]
    for d,row in enumerate(lp):
        if 1<=d<=4:
            bd,st=sector(d,row)
            S[28-d]=min(S[28-d],up(bd))
            stats.append(st)
            continue
        n=28-d
        a,b,c,u,*z=[R(x,10**9) for x in row]
        assert min(z)>=0
        def value(k):return R(C(28-k[1],k[0])*C(28-k[2],k[0]),C(28,k[0]))
        transfers=[]
        for q in (1,2):
            for i in range(3):
                for t in range(3):
                    if i==t:continue
                    w=list(ks);w[i]-=q;w[t]+=q
                    if max(w)<11:continue
                    assert sum(sorted(w)[:2])<=16 or sorted(w) in [[6,11,11],[7,10,11],[8,9,11]]
                    transfers.append((i,t,q,value(w)/value(ks)))
        assert len(transfers)==9
        for i,k in enumerate(ks):
            for w in range(2*d+1):
                for degree in range(w%2,min(2*k-w,2*n-2*k+w)+1,2):
                    j=(2*k-w-degree)//2
                    h=n-degree-j
                    gain=R(j*(h+1))
                    for fee,(source,dest,q,r) in zip(z[6:15],transfers,strict=True):
                        if i==source:
                            term=j*(h+1) if q==1 else R(j*(j-1)*(h+1)*(h+2),4)
                            gain-=fee*term/C(n,q)
                        if i==dest:
                            term=h*(j+1) if q==1 else R(h*(h-1)*(j+1)*(j+2),4)
                            gain+=fee*r*term/C(n,q)
                    price=[a,b,c][i]+u*w
                    if not degree:
                        coeff=R(C(n,j),C(28,k))
                        for p in range(3):
                            if w in {0,2*d} or (w==2 and p==i):
                                price+=z[2*p]*coeff
                        if w in {0,2*d,2}:price+=z[1+2*i]*coeff
                    if d==2:
                        if degree:gain+=z[15]*[R(7,20),R(91,200),R(7,20),0,0][w]
                        else:
                            gain-=z[15]*((w==2)+sum(R(14,5)*coeff*(2 if w in (0,4) else 2*int(p==i)) for p in range(3)))
                    assert gain<=price
                    levels+=1
        T=a+b+c+2*d*u+sum(P*z[2*i]+R(v[i+1],10**9)**2*z[2*i+1] for i in range(3))
        if d==2:T+=R(6*14,5)*P*z[15]
        S[n]=min(S[n],up(T/3))
    j=0;cost=0
    while j<28:
        t,i=max(((S[i]-S[j])/(i-j),i) for i in range(j+1,29))
        cost+=(i-j)*max(0,t)**2
        if t<=0:break
        j=i
    assert cost<H
    return H-cost,levels,stats

from replayinner30 import treecheck

def bound(tree,lp,w):
    ks=(8,9,11)
    eta=[595,560,504]
    v=[569273096]+[i*10**6 for i in eta]
    validate(8,28,v,w)
    assert len(lp)==7 and all(len(l)==19+(a==2) and all(type(i) is int for i in l) for a,l in enumerate(lp) if a not in (1,2,3,4))
    H=sum(R(j*(29-j),84) for j in ks)-R(1229,2000)
    P=R(37,100)
    margin=active(ks,v,H,P,lp)
    # Exact dimension cutoff and direct expansion in T at each s.
    x=R(543,500)
    tau=1-R(2,29-min(ks))
    g=(R(1,3)+tau*x)/(R(1,3)+R(3,2)*(x-R(1,3))**2+3*tau*x*x)
    least=1
    for s in range(2,C(56,2)+1):
        t=H+x*(s-1)
        u=t+R(s,3)
        top=t/s
        g1=(R(1,3)+tau*top)/(R(1,3)+R(3,2)*(top-R(1,3))**2+3*tau*top**2)
        cost=t+R(s,9)+s*(t+u)/28+((2*s-1)*g1+(s-1)**2*g-R(s*s,28))/4
        slack=3*(2*t*t+u*u)/56-cost
        assert slack>0 and 3*(2*t+u)>28+2*s
        least=min(slack,least)
    return treecheck(tree,ks,eta,P),margin,least,component_limits()

def read(row):
    tree,lp,w,den,indices,mults=row
    assert den>0 and all(type(v) is int for v in [den,*indices,*mults])
    assert indices==sorted(set(indices)) and indices[0]>=0 and indices[-1]<len(mults)
    assert len(indices)==114 and len(mults)==855
    assert len(w)==6 and all(len(p)==2 and all(type(i) is int and i>0 for i in p) for p in w)
    d=[R(*p)for p in w]
    y=[v*den for v in mults]
    for i in indices:y[i]//=den
    count=pos=blocks=0
    total=Sum()
    for dim,rows in alternate(d):
        cs=y[pos:pos+len(rows)]
        test_signs(dim,cs)
        for multiplier,r in zip(cs,rows,strict=True):
            for i,z in r.items():total[i]=total.get(i,0)+multiplier*z
        pos+=len(rows);blocks+=dim>0;count+=dim
    assert pos==len(y) and len(total)==len(indices)
    assert not any(total.values())
    return pos,blocks,count,len(total),bound(tree,lp,w)
def source():
    with gzip.open(Path(__file__).with_name('sharp56.json.gz')) as f:return json.load(f)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print('transfer',read(source()))
