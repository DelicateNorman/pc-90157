"""Exact arithmetic for the 70-orbital induction, replay."""
from functools import cache
from itertools import combinations,groupby
from math import comb as C,prod,isqrt
from pathlib import Path
from fractions import Fraction as Q
import gzip,json
from closeparams70 import triples,thresholds,eta70,prefix70,params,counts,ranges,floors
from replaytwelve28 import R,choose,Sum,unit,test_signs

def constants(r):
    P,u,v=thresholds[r]
    return R(u,1000),R(P,1000),R(v,100)

def alternate(r0,caps,case=0):
    last=6
    m=35
    c=triples[r0]
    k=c[1]
    n=m*2
    b=tuple(x*2 for x in c)

    short=(b[0],b[1],min(b[2],n-b[2]))

    @cache
    def sw(i,s):
        if r0==30 and i==1:i=0
        if r0==31 and i==2:i=1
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
        # On the repeated pair the transfer weights reduce to the
        # even self weights. Both cross pairs also have identical weights.
        if r0 in (30,31):
            repeated=(0,1) if r0==30 else (1,2)
            if (i,j)==repeated:return Sum() if s%2 else sw(i,s)
            i,j=(0,2) if r0==30 else (0,1)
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
    f=phi(*c)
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
        if (x+y,x)>(c[0]+k,c[0]):return None
        return phi(*parts)/phi(*c)

    for i in range(3):yield 0,[sum(T(i,z,1) for z in range(3))-unit*b[i]]
    for i in (0,1):yield 0,[transfer(i,2,0)-F]
    yield 1,[gap]
    yield 1,[unit]
    if c[0]==k:yield 1,[T(0,1,2*k)-unit]
    if c[2]==k:yield 1,[T(1,2,2*k)-unit]
    for i,j in combinations(range(3),2):
        for h in range(b[i]+1):
            yield 1,[W(i,j,h)]
            yield 1,[Q(i,j,h)]

    if case>=6:
        term=Sum()
        for i,j in combinations(range(3),2):
            a,d=b[i],b[j]
            # Independently recover the first primitive coefficient.
            q=R(d-3,a+d-6)
            w0=q*R(C(a-2,2),C(a+d-4,2))+(1-q)*R(C(d-2,2),C(a+d-4,2))
            k1=R(q*C(a-1,3)-(1-q)*C(d-1,3),3*w0*C(a+d-2,3))
            for order,price in [(1,(a+d-2)*k1*k1*(R((47,47,32)[3-i-j] if r0==30 else 50 if r0==31 else (25 if 3-i-j==2 else 50) if r0 in (27,28) else 34 if r0 in (22,23,26,29) else 31,100) if r0 in (12,17,22,23,24,26,27,28,29,30,31) else R(1,4))),(2,(R((47,47,32)[3-i-j] if r0==30 else 50 if r0==31 else (25 if 3-i-j==2 else 50) if r0 in (27,28) else 34 if r0 in (22,23,26,29) else 31,100) if r0 in (12,17,22,23,24,26,27,28,29,30,31) else R(1,4))),(4,R(1))]:
                term+=W(i,j,order)*price*C(a+d-2*order,d-order)*((10,10,19)[3-i-j] if r0==30 else 1 if r0==31 else (1,2,5)[3-i-j] if r0==28 else (2,3,8)[3-i-j] if r0 in (27,29) else (1,2,6)[3-i-j] if r0==26 else (4,7,21)[3-i-j] if r0==22 else 1+(j==1)*(4 if r0 in (17,23) else 1))
        yield 1,[term*(1/f)-unit*R(floors[r0][case-6][1],1000 if r0 in (12,17,22,23,24,26,27,28,29,30,31) else 10)]
    for i in range(3):
        for to in range(3):
            if to==i:continue
            for h in range(4,last+1,2):
                factor=move(i,to,h)
                if not factor:continue
                for t in range(3):
                    yield 1,[transfer(t,to,b[t]-h)*factor-T(i,t,h)]

    for i in range(2):
        if c[i]>(7 if r0<4 else 8):continue
        yield 1,[unit*phi(c[i],c[i],m-2*c[i])-transfer(i,i,0)]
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
    center=avg-e*R(11,100)
    ncase=5*bool(params[r0])
    if case>=5:
        ceiling,caps2,mix,(A,slope),prices=params[r0]
        rem=sandwich(center,e*R(ceiling,100)-avg)
        a=[R(33,3*(34-k)) for k in c]
        inner3=[sum(M(i,k,3)*w for k,w in enumerate(a)) for i in range(3)]
        theta=sum(h*w for h,w in zip(inner3,a))
        # Eliminate the last centered density by the one-body equation.
        g,l=b[0]-b[2],b[1]-b[2]
        variance=T(0,0,1)*g**2+T(1,1,1)*l**2+T(0,1,1)*(2*g*l)-unit*R((g*b[0]+l*b[1])**2,n)
        # The multipliers use the full expansion. Undo the elimination
        # by restoring the coefficients of the three one-body equations.
        for i in range(3):
            eq=sum(T(i,k,1) for k in range(3))-unit*b[i]
            variance+=eq*((b[2]-20)*(2*b[i]-b[2]-20))
        full=sum((T(i,j,1)-unit*R(b[i]*b[j],n))*((b[i]-20)*(b[j]-20))
                 for i in range(3) for j in range(3))
        assert not any((full-variance).values())
        coeff=zip(prices[:3],prices[3:6],mix,strict=True)
        result=theta*R(prices[6]+prices[7],100000)
        result+=(unit*A+rem*R(slope,100))*R(225000,prices[6])
        result+=variance*R(25000*caps2[3],4489*prices[7])
        for i,(x,y,cap) in enumerate(coeff):
            s,t=sorted(set(range(3))-{i})
            l=C(b[s],2)+C(b[t],2)
            err=(upper(s,t,2,1,1)-gap*R(l*l,C(n-b[i],2)))*R(1,4*f)
            J=(e*x+avg*y)*R(1,100000)
            err+=sandwich(J,d[i])-times(u[s]+u[t],J)
            cost=a[i]*R(100000,y)
            L=66-b[i]
            result+=err*(cost*cost*R(3*L,4))+theta*R(2*cap,L*(L+1))
            result-=(sum(inner3)+inner3[i]*R(3*x-150000,100000))*cost
        yield 1,[result]
    if case<ncase:
        k=case%5
        ceiling,limits,*_=params[r0]
        if k<3:row=times(u[k],u[k])
        elif k==3:row=times(center,center)
        else:row=sandwich(center,e*R(ceiling,100)-avg)
        yield 1,[row-unit*limits[k]]

    loss,_,edge=constants(r0)
    top=sum(R(t*(36-t),105) for t in c)-loss
    p=sum(R(t*(t-1),3*m*(m-1)) for t in c)
    if case>=5:
        h,g=ranges[r0][case-5]
        edge=R(g,100)
        if h:top=R(h,1000 if r0 in (12,17,22,23,24,26,27,28,29,30,31) else 100)
    def compare(*v):
        return sandwich(sum((q*z for q,z in zip(v,[e,*u,*H[:2]])),Sum()),e*top-avg)
    yield quad(6,compare)
    yield 1,[unit*((top-p)**2*(top-edge)+p*p*edge*C(n,2)
                   -(2*edge*p+p*p)*R(sum(C(t,2) for t in b),3))
             +times(avg,avg)*(edge+2*p)-sandwich(avg,avg)]

def validate(r0,m,v,w):
    s,*eta=map(lambda t:R(t,10**9),v)
    j=triples[r0]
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

def sector(index,d,tree):
    assert 0<=index<len(triples) and 1<=d<=4
    ks=list(triples[index])
    n=35-d
    target=R(prefix70[index][d],100)
    def value(k):return R(C(35-k[1],k[0])*C(35-k[2],k[0]),C(35,k[0]))
    states=[]
    for i,k in enumerate(ks):
        for w in range(2*d+1):
            for r in range((2*k-w)//2,-1,-1):
                b=2*k-w-2*r
                if b+r<=n:states.append((i,w,b,r))
    paired=value(ks)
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
                sq=R(num*num,C(n-x,p)*C(n-y,q)*C(n-l,r))*cost/paired
                maximum=max(maximum,sq)
                terms[k].append((h,z,up1(sq,10**14)))
        root.append([R(0),R(1) if l else up1(maximum,10000)])
    moves=[]
    for q in (1,2):
        for s,t in [(0,1),(0,2),(1,0),(1,2),(2,0),(2,1)]:
            w=ks.copy();w[s]-=q;w[t]+=q
            if (sum(sorted(w)[:2]),min(w))>(sum(ks[:2]),ks[0]):continue
            moves.append((s,t,q,value(w)/value(ks)))
    offset=10+len(moves)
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
        assert len(t)==N and len(i)==offset+3*len(box)+40*int(d in (2,3))
        F=[R(y,10**11)for y in i]
        P=R(thresholds[index][0],1000)
        eta=[R(x,1000)for x in eta70[index]]
        cost=sum(F[:3])+2*d*F[3]+sum(F[4+2*i]*P+F[5+2*i]*eta[i]**2 for i in range(3))
        diag=[]
        for a,w,b,z in states:
            h=n-b-z
            y=F[a]+F[3]*w-z*(h+1)
            for rate,(s,c,q,ratio) in zip(F[10:offset],moves,strict=True):
                if a==s:y+=rate*R(z*(h+1) if q==1 else z*(h+1)*(z-1)*(h+2)//4,C(n,q))
                if a==c:y-=rate*ratio*R(h*(z+1) if q==1 else h*(z+1)*(h-1)*(z+2)//4,C(n,q))
            if not b:
                mult=R(C(n,z),C(35,ks[a]))
                for s in range(3):
                    if w in (0,2*d) or (w==2 and (a==s or (index in (12,23) and max(a,s)<2) or (index in (24,28) and min(a,s)>0))):
                        y+=F[4+2*s]*mult
                if w in (0,2,2*d):y+=F[5+2*a]*mult
            diag.append(y)
        scale=10**25
        A=[[0]*N for _ in range(N)]
        for idx,k in enumerate(base):
            lo,hi=box[idx]
            s=offset+idx*3
            price,rebate,coef=F[s:s+3]
            cost+=price*hi**2-rebate*lo**2-coef*lo*hi
            diag[k]+=price-rebate+coef
            for u,v,y in terms[k]:
                assert u<v
                A[u][v]+=int((-scale*y*coef*(lo+hi))//2)
        if d in (2,3):
            # Rebuild the quadratic terms from the two paired contributions
            # to the complementary outside projection.
            from math import factorial as fac
            bounds=dict(zip(base,box,strict=True))
            def pos(s,v):return states.index((s,v,0,ks[s]-v//2))
            def beta(s,v):return R(C(n,ks[s]-v//2),C(35,ks[s]))
            def c2(a,s,h):
                p,q,r=ks[a]+1-d,ks[s],ks[h]-1
                assert p+q+r==n
                return R(fac(n)//fac(p)//fac(q)//fac(r),1)**2/(
                    C(n,p)*C(n,q)*C(n,r)*paired*beta(s,0)*beta(h,2))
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
                a=pos(i,2*d-2)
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
            for h,l in zip([P/3,2*P/5,9*P/20,P/2],F[-4:],strict=True):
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

def active(ks,v,H,P,lp,cache0):
    tau=1-R(2,36-ks[0])
    def up(t):return R(isqrt(int(t*10**20))+1,10**10)
    cap=up(H*(R(1,3)+tau*H)/(R(1,2)-H+(R(3,2)+3*tau)*H*H))
    S=[i*cap for i in range(36)]
    levels=0;stats=[]
    for d,row in enumerate(lp):
        if d in prefix70[triples.index(ks)]:
            if d not in cache0:cache0[d]=sector(triples.index(ks),d,row)
            cap0,st=cache0[d]
            S[35-d]=min(S[35-d],up(cap0))
            stats.append(st)
            continue
        n=35-d
        a,b,c,u,*z=[R(x,10**9) for x in row]
        assert min(z)>=0
        def value(k):return R(C(35-k[1],k[0])*C(35-k[2],k[0]),C(35,k[0]))
        transfers=[]
        for q in (1,2):
            for i in range(3):
                for t in range(3):
                    if i==t:continue
                    w=list(ks);w[i]-=q;w[t]+=q
                    a1,a2,a3=sorted(w)
                    if (a1+a2,a1)>(ks[0]+ks[1],ks[0]):continue
                    upper=value(ks)
                    transfers.append((i,t,q,value(w)/upper))
        assert len(z)==6+len(transfers)
        for i,k in enumerate(ks):
            for w in range(2*d+1):
                for degree in range(w%2,min(2*k-w,2*n-2*k+w)+1,2):
                    j=(2*k-w-degree)//2
                    h=n-degree-j
                    gain=R(j*(h+1))
                    for fee,(source,dest,q,r) in zip(z[6:],transfers,strict=True):
                        if i==source:
                            term=j*(h+1) if q==1 else R(j*(j-1)*(h+1)*(h+2),4)
                            gain-=fee*term/C(n,q)
                        if i==dest:
                            term=h*(j+1) if q==1 else R(h*(h-1)*(j+1)*(j+2),4)
                            gain+=fee*r*term/C(n,q)
                    price=[a,b,c][i]+u*w
                    if not degree:
                        coeff=R(C(n,j),C(35,k))
                        for p in range(3):
                            if w in {0,2*d} or (w==2 and (p==i or (ks in ((9,9,17),(10,10,15)) and max(p,i)<2) or (ks in ((7,14,14),(9,13,13)) and min(p,i)>0))):
                                price+=z[2*p]*coeff
                        if w in {0,2*d,2}:price+=z[1+2*i]*coeff
                    assert gain<=price
                    levels+=1
        T=a+b+c+2*d*u+sum(P*z[2*i]+R(v[i+1],10**9)**2*z[2*i+1] for i in range(3))
        S[n]=min(S[n],up(T/3))
    # A prefix cannot exceed any longer one.
    S=[min(S[i:]) for i in range(36)]
    j=0;cost=0
    while j<35:
        t,i=max(((S[i]-S[j])/(i-j),i) for i in range(j+1,36))
        cost+=(i-j)*max(0,t)**2
        if t<=0:break
        j=i
    assert cost<H
    return H-cost,levels,stats

from replayinner30 import treecheck

def bound(r,v,tree,lp,w):
    ks=triples[r]
    loss,P,x=constants(r)
    assert len(v)==4 and all(type(i)is int for i in v)
    eta=[i//10**6 for i in v[1:]]
    assert all(i%10**6==0 for i in v[1:])
    assert tuple(eta)==eta70[r]
    validate(r,35,v,w)
    assert len(lp)==(20 if r in (12,17,22,23,24,26,27,28,29) else 7) and all(type(i) is int for d,row in enumerate(lp) if d not in prefix70[r] for i in row)
    cache0={}
    H=sum(R(j*(36-j),105)for j in ks)-loss
    margin=active(ks,v,H,P,lp,cache0)
    return treecheck(tree,ks,eta,P),margin,orbital(H,x,ks)

def orbital(H,x,ks):
    # Exact dimension cutoff and direct expansion in T at each s.
    tau=1-R(2,36-min(ks))
    g=(R(1,3)+tau*x)/(R(1,3)+R(3,2)*(x-R(1,3))**2+3*tau*x*x)
    least=1
    for s in range(2,C(70,2)+1):
        t=H+x*(s-1)
        u=t+R(s,3)
        top=t/s
        g1=(R(1,3)+tau*top)/(R(1,3)+R(3,2)*(top-R(1,3))**2+3*tau*top**2)
        cost=t+R(s,9)+s*(t+u)/35+((2*s-1)*g1+(s-1)**2*g-R(s*s,35))/4
        slack=3*(2*t*t+u*u)/70-cost
        assert slack>0 and 3*(2*t+u)>35+2*s
        least=min(slack,least)
    return least

def verify(r,w,den,indices,mults,case=0):
    assert 0<=r<len(triples) and len(indices)==counts[r][1]
    assert len(mults)==counts[r][0]+(case>=6) and 0<=case<nrecords(r)
    assert den>0 and all(type(v) is int for v in [den,*indices,*mults])
    assert indices==sorted(set(indices)) and indices[0]>=0 and indices[-1]<len(mults)
    assert len(w)==6 and all(len(p)==2 and all(type(i) is int and i>0 for i in p) for p in w)
    d=[R(*p)for p in w]
    y=[v*den for v in mults]
    for i in indices:y[i]//=den
    count=pos=blocks=0
    total=Sum()
    for dim,rows in alternate(r,d,case):
        cs=y[pos:pos+len(rows)]
        test_signs(dim,cs)
        for multiplier,r in zip(cs,rows,strict=True):
            for i,z in r.items():total[i]=total.get(i,0)+multiplier*z
        pos+=len(rows);blocks+=dim>0;count+=dim
    assert pos==len(y) and len(total)==len(indices),(len(total),len(indices))
    assert not any(total.values())
    return pos,blocks,count,len(total)

def nrecords(i):return 5*bool(params[i])+len(ranges[i])
def source():
    from closeparams70 import read_all
    return read_all()
def run(i,row):
    v,t,lp,w,recs=row
    assert len(recs)==nrecords(i)
    print(i,'spectral',bound(i,v,t,lp,w),flush=True)
    from replaycostlast70 import scalar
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
