"""Independent transfer-coordinate and orbital verification."""
from functools import cache
from itertools import combinations,groupby
from math import comb as C,prod,isqrt
from pathlib import Path
from fractions import Fraction as Q
import gzip,json
from replaytwelve28 import R,choose,Sum,unit,test_signs
from replayprofile14 import upper,D,cost
from math import ceil
@cache
def signs(m,r,s,k):
    def fourth(l):
        N=16
        def moment(i):
            lo=max(0,N-(m-l))
            return R(sum(C(l,j)*C(m-l,N-j)*(m*j-N*l)**i for j in range(lo,min(N,l)+1)),C(m,N))
        return R(l*(m-l)**4+(m-l)*l**4,(m*l*(m-l))**2),moment(4)/moment(2)**2
    x0,y0=fourth(1)
    x1,y1=fourth(m//2)
    slope=(y0-y1)/(x0-x1)
    assert slope<0 and y0+slope*(R(1,m)-x0)<R(43,25)**2
    s,k=[R(int(v.numerator),int(v.denominator)) for v in (s,k)]
    minus=k-R(19,1000)
    plus=2*k-minus
    assert 0<minus<plus and k<1
    p=q=h=R(1)
    charges=[]
    for j in range(16-r):
        p*=R(r-j,m-r-j)
        q*=R(16-r-j,m-16+r-j)
        h*=R(m-16-j,16-j)
        assert minus*plus>p*q
        charges.append(h*(p*plus+q*minus+(2 if j else -2)*p*q)/(minus*plus-p*q))
    B=max(charges)
    D=max(charges[1:])
    T=3*s/(2-s)
    assert 1<T<3
    # Complete the square by evaluating at its critical point.
    def high(z):
        a=(T-z)/2
        t=(plus-minus)*a/(2*(1+k))
        return k+a*a-z-t*t-(minus*(a+t)**2+plus*(a-t)**2)/2
    def upper(l,h):return D*(1-l*l)+(B-D)*h*(h+R(7,5))
    for j in range(4096):
        u=k+(1-k)*j/4096
        v=u+(1-k)/4096
        if high(u)>=0:
            assert high(u)*upper(u,v)<(T-v)**2*(1-v)**2/2
    return True


def alternate(r0,m,edge,caps,shift,low,alpha,sq):
    last=6
    k=16-r0
    c=(r0,k,m-16)
    n=m*2
    b=tuple(x*2 for x in c)

    short=(b[0],b[1],min(b[2],32))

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
        if x+y==16 and x>r0:return None
        if i==2:
            assert h==2
            return None
        if parts[i]==1:
            assert r0==4 and h==6 and i==0
            return caps[3-i-j]/f
        assert x+y<=16
        return phi(*parts)/f

    for i in range(3):yield 0,[sum(T(i,z,1) for z in range(3))-unit*b[i]]
    for i in (0,1):yield 0,[transfer(i,2,0)-F]
    yield 1,[gap]
    yield 1,[unit]
    for i,j in combinations(range(3),2):
        for h in range(b[i]+1):
            yield 1,[W(i,j,h)]
            yield 1,[Q(i,j,h)]

    for i in range(2):
        for to in range(3):
            if to==i:continue
            for h in range(4,last+1,2):
                factor=move(i,to,h)
                if not factor:continue
                for t in range(3):
                    yield 1,[transfer(t,to,b[t]-h)*factor-T(i,t,h)]

    if r0<=7:yield 1,[unit*phi(r0,r0,m-2*r0)-transfer(0,0,0)]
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

    p=R(240,m*(m-1))
    if edge:
        yield 1,[unit*((caps[2]-p)**2*(caps[2]-edge)+p*p*edge*C(n,2)-(2*edge*p+p*p)*496)
                 +times(d[2],d[2])*(edge+2*p)-sandwich(d[2],d[2])]


        j=H[0]+H[1]-e*R(16,m)
        v=d[2]-e*p-j*alpha
        charge=(caps[2]-p+shift*alpha)**2*(caps[2]-edge)
        yield 1,[unit*charge-sandwich(v,d[2]-e*edge)]
    if sq:yield 1,[times(d[2],d[2])-unit*(496*p+sq)]
    if low:
        # Use the smaller side of the last split.
        t=short[2]
        yield 1,[z(2,1)-unit*(R(t*t,n)+low)]


def validate(r0,m,v,w):
    s,*eta=map(lambda t:R(t,10**9),v)
    j=[r0,16-r0,m-16]
    o=[R(q,m-q) for q in j]
    z=[R(q*(q-1),(m-q)*(m-q-1)) for q in j]
    assert R(1,2)<s<1 and (2*s-1)**2>1-8*prod(o)
    assert s*s>z[0]*z[1]
    assert s*(s*s-z[0]*z[1])>z[2]*(s*(z[0]+z[1])+2*z[0]*z[1])
    for i,q in enumerate(j):
        a=eta[i]
        p=(3*s-(2-s)*a)
        u=4*(2-s)**2
        if i==2:assert signs(m,r0,s,a)
        else:
            assert 0<a<1 and p>0 and a*u>p*p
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




def read(t):
    z,a,x,price,lo,v,w,den,indices,mults=t
    h,co=737,66
    assert v[0]==675697370 and v[-1]==334000000
    assert den>0 and all(type(u) is int for u in [den,*indices,*mults,*v,*t[:5]])
    assert indices==sorted(set(indices)) and indices[0]>=0 and indices[-1]<len(mults) and len(indices)==114
    y=[s*den for s in mults]
    for j in indices:y[j]//=den
    validate(7,32,v,w)
    d=[R(x,y) for x,y in w]
    if h:d[2]=R(8704-h,1024)
    count=pos=blocks=0
    total=Sum()
    for dim,rows in alternate(7,32,R(x,100),d,R(price,10000),R(a,1000),R(co,100),R(lo,100)):
        cs=y[pos:pos+len(rows)]
        test_signs(dim,cs)
        for m,row in zip(cs,rows,strict=True):
            for i,z in row.items():total[i]=total.get(i,0)+m*z
        pos+=len(rows);blocks+=dim>0;count+=dim
    assert pos==len(y) and len(total)==len(indices)
    assert not any(total.values())
    return pos,blocks,count,len(total)
from replayphase64 import phases

d=Q(7967,1024)
p=Q(240,992)

def profiles():
    S=[int(upper(Q(4*j*j,17)/(d-1))*D) for j in range(33)]
    S[32]=int(upper(Q(11671,50)/d)*D)
    for n in range(21,31):
        top=Q(0)
        for u in range(min(n,32)+1):
            for l in range(min(n-u,(32-u)//2)+1):
                w=32-u-2*l
                if w>64-2*n:continue
                r=Q(C(n,l),C(32,16)) if u==0 and n>=29 else Q(0)
                top=max(top,l*(n-u-l+1)-r*({29:120,30:62}.get(n,0)))
        if n==29:top+=120*Q(167,500)**2
        if n==30:
            assert top==225
            top=(64*top+62*Q(23567,100))/126
        S[n]=min(S[n],int(D*upper(top/d)))
    a=cost(S)
    assert a<1
    print('secants',ceil(10**10*a))

def region(x,g):
    # Independent cover of the triangle of putative offending pairs.
    H=(x+Q(9,5)*d)*Q(5,14)
    def visit(l,r,u,v):
        u=max(u,x+Q(9,5)*(d-r))
        l=max(l,u)
        v=min(v,r)
        if l>r or u>v:return 0
        assert min(l,u)>1
        c=Q(4,17)
        weight=Q(5,8)
        def root(b):
            return upper(g*(2*c*((1+2*b)/(l-1)+b*b/(u-1))-(1+b)**2/16))
        G=l+weight*u
        F=G-root(weight)
        price=c*(2+3/(l-1)+2*weight*(1+(v+2)/(l-1))+weight**2*(2+3/(u-1)))
        if F>0 and G*G+F*F>16*(r+weight**2*v+price+root(weight**2)/2):
            return 1
        assert max(r-l,v-u)>Q(1,10**6)
        if r-l>v-u:
            b=(l+r)/2
            return visit(l,b,u,v)+visit(b,r,u,v)
        b=(u+v)/2
        return visit(l,r,u,b)+visit(l,r,b,v)
    return visit(H,d,x,d)

def check(data):
    assert len(data)==7
    assert data[0][:5]==[0,0,0,0,8600] and data[1][:5]==[0,650,0,0,0]
    end=650
    cells=[]
    for z,l,e,b,s,*_ in data[2:]:
        assert 0<=l<z==end and not s and b>0
        end=l
        x,g,t=Q(e,100),Q(z,1000),Q(b,10000)
        assert p<1<x<d-Q(1,10)
        cells.append(region(x,g))
        a=Q(33,50)
        assert (d-p)**2>86*Q(9,14)
        def need(y):return ((y-p)**2+a*a*g/(8*(x-1))-(d-p+a*t)**2)/(2*a*(y-p))
        h=d-Q(1,10)
        assert x/17-Q(1,2)>=need(x) and h/17-Q(1,2)>=need(h)
        assert need(d)<0 and 2*need(d)**2>=g*(Q(4,17)/(h-1)-Q(1,32))
    assert end==0
    print('triangles',cells)
    return [sum(col) for col in zip(*(read(t) for t in data),strict=True)]

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    phases()
    profiles()
    with gzip.open(Path(__file__).with_name('dual64.jsonl.gz')) as f:
        print('transfer comparison',check(list(map(json.loads,f))))
