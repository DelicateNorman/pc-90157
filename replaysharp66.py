"""Transfer-coordinate certificate for (10,11,12)."""
from functools import cache
from itertools import combinations,groupby
from math import comb as C,prod,isqrt
from pathlib import Path
from fractions import Fraction as Q
import gzip,json
from sharptables66 import triples,thresholds,params,counts
from replaytwelve28 import R,choose,Sum,unit,test_signs

def constants(r):
    P,u,v=thresholds[r]
    return R(u,1000),R(P,1000),R(v,100)

def endpoint_factor(parts):
    t=sorted(parts)
    if t==[9,10,14]:return R(203,200)
    if t==[9,11,13]:return R(201,200)
    if t==[10,10,13]:return R(103,100)
    if t==[10,11,12]:return R(2007,2000)
    return R(1)

def alternate(r0,caps,case=0):
    last=6
    m=33
    c=triples[r0]
    k=c[1]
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
        return phi(*parts)*endpoint_factor(parts)/f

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

    for i in range(3):
        for to in range(3):
            if to==i:continue
            for h in range(4,last+1,2):
                factor=move(i,to,h)
                if not factor:continue
                for t in range(3):
                    yield 1,[transfer(t,to,b[t]-h)*factor-T(i,t,h)]

    yield 1,[unit*(R(2007,2000)*f)-F]
    for i,weight in enumerate((R(103,100),R(1),R(1))):
        a=c[i]
        yield 1,[unit*(weight*phi(a,a,m-2*a))-transfer(i,i,0)]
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
    stages=params[r0]
    ncase=5*len(stages)
    if case>=5:
        ceiling,caps2,mix,aff,prices,_=stages[case//5-1]
        V=times(center,center)-unit*caps2[3]
        rem=sandwich(center,e*R(ceiling,100)-avg)-unit*caps2[4]
        a=[R(31,3*(32-k)) for k in c]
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
        if case==20:
            result+=(unit*15+(rem+unit*caps2[4])*R(27,10))*R(225000,prices[6])
        else:
            result+=(unit*(aff[0]*1000)+V*aff[1]+rem*aff[2])*R(225,prices[6])
            # Projecting off the one-particle identity removes 4/66 of the fourth moment.
            moment=times(center,center)*R(ceiling-11,100)-sandwich(center,e*R(ceiling,100)-avg)
            saving=moment*12-times(center,center)*36
            result-=saving*R(900000,66*prices[6])
        result+=variance*R(25000*caps2[3],3969*prices[7])
        for i,(x,y,cap) in enumerate(coeff):
            s,t=sorted(set(range(3))-{i})
            l=C(b[s],2)+C(b[t],2)
            err=(upper(s,t,2,1,1)-gap*R(l*l,C(n-b[i],2)))*R(1,4*f)
            J=(e*x+avg*y)*R(1,100000)
            err+=sandwich(J,d[i])-times(u[s]+u[t],J)
            cost=a[i]*R(100000,y)
            L=62-b[i]
            result+=err*(cost*cost*R(3*L,4))+theta*R(2*cap,L*(L+1))
            result-=(sum(inner3)+inner3[i]*R(3*x-150000,100000))*cost
        yield 1,[result]
    if case<ncase:
        k=case%5
        ceiling,limits,*_=stages[case//5]
        if k<3:row=times(u[k],u[k])
        elif k==3:row=times(center,center)
        else:row=sandwich(center,e*R(ceiling,100)-avg)
        yield 1,[row-unit*limits[k]]

    loss,_,edge=constants(r0)
    top=sum(R(t*(34-t),99) for t in c)-loss
    p=sum(R(t*(t-1),3*m*(m-1)) for t in c)
    def compare(*v):
        return sandwich(sum((q*z for q,z in zip(v,[e,*u,*H[:2]])),Sum()),e*top-avg)
    yield quad(6,compare)
    yield 1,[unit*((top-p)**2*(top-edge)+p*p*edge*C(n,2)
                   -(2*edge*p+p*p)*R(sum(C(t,2) for t in b),3))
             +times(avg,avg)*(edge+2*p)-sandwich(avg,avg)]

def verify(r,w,den,indices,mults,case=0):
    assert r==19 and triples[r]==(10,11,12) and len(indices)==counts[r][1]
    assert len(mults)==counts[r][0]+(case//5 in range(1,len(params[r]))) and 0<=case<(5*len(params[r])+1)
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
    assert pos==len(y) and len(total)==len(indices)
    assert not any(total.values())
    return pos,blocks,count,len(total)

from math import comb
def high(t):
    K=Q('7.04');h=Q('.11')
    D=Q('.5')-t+Q(17,4)*t*t
    top=Q(1,3)+Q(11,12)*t
    w=(t-h)**2
    rho=(K-t)*w
    u=t-Q('1.06')
    L=65*h*h+Q(23,3)*Q('.14')
    return (D*(15+Q('2.7')*rho+Q(2,33)*w*w)-2*top*w*w,
       D*(Q('2.7')*u*u-2*L*u-2*(38-rho)*(Q('.00014')+Q('.00476')*u+Q('.01152')*u*u))-4*top*w*u)
def coeff(fn,n=7):
    vals=[fn(Q('5.5')+Q('1.54')*k/n)for k in range(n+1)]
    b=[0]*(n+1)
    p=[1]
    for k,v in enumerate(vals):
        e=(v-sum(x*Q(k,n)**j for j,x in enumerate(b)))/sum(x*Q(k,n)**j for j,x in enumerate(p))
        for j,x in enumerate(p):b[j]+=e*x
        p=[x-y*Q(k,n)for x,y in zip([0]+p,p+[0])]
    return [sum(b[j]*Q(comb(i,j),comb(n,j))for j in range(i+1))for i in range(n+1)]

def top_check():
    from replayaffine66 import odd,certify_sum
    for t,(_,lim,mix,_,z,_) in enumerate(params[19]):
        assert len(z)==8 and all(x>0 for x in z+mix+lim)
        for p,u,m in zip((20,22,24),lim[:3],mix,strict=True):
            assert odd(p+1)*u<m*m
            for a in range(4):
                assert 2*(63-p)*(a*(61-p+a)-(62-p))<=a*(a-1)*(62-p+a)*(61-p+a)
        print('Bernstein bounds',t,certify_sum(19,t,table=params))
    k,lim,_,aff,_,scalar=params[19][-1]
    assert k==704 and lim[-2:]==[55,38] and thresholds[19][1:]==(614,106)
    assert scalar==[36,3396,238,1152,3382] and aff==[261,3736,1399]
    # Triangular relaxation with 0 <= 1.54 V <= R <= 38.
    for x,y in [(0,0),(0,38),(Q(1900,77),38)]:
        psi=261+Q(467,125)*(x-55)+Q(1399,1000)*(y-38)-Q(2,33)*(Q(1179,25)*x-12*y)
        assert psi<15+Q(27,10)*y
    assert 9*3382<78650+Q(23000*14,3) and Q(38,9)<Q(444,100)
    for k in (0,1):
        values=coeff(lambda t:high(t)[k])
        print('degree 7 minimum coefficient',k,min(values))
        assert min(values)>0

def main():
    from replayall66 import bound,source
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
