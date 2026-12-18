"""Independent replay (optional gmpy2 acceleration) in transfer weights and self purities."""
try:
    from gmpy2 import mpq as R
except ImportError:
    from fractions import Fraction as R
from functools import cache
from itertools import combinations
import gzip
from math import comb as C, prod, gcd
from pathlib import Path
import json


def choose(n,h):
    return C(n,h) if n>=0 else (-1)**h*C(h-1-n,h)


class Sum(dict):
    def __add__(self,x):
        w=Sum(self)
        if x:
            for i,c in x.items():w[i]=w.get(i,0)+c
        return w
    __radd__=__add__

    def __mul__(self,x):
        return Sum((i,c*x) for i,c in self.items())
    __rmul__=__mul__

    def __sub__(self,x):return self+x*(-1)


unit=Sum({():1})


def alternate(m,k):
    c=(5,k,m-k-5)
    caps=[R(q*(m-q+1),m) for q in [*(m-x for x in c),*c]]
    n=m*2
    b=tuple(x*2 for x in c)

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
            t=min(h,b[i]-h)
            return Sum({(i,t):1}) if t else unit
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

    def gram4(a):
        i,j=sorted(set(range(3))-{a})
        def vec(q):
            return [R(C(m-q+t,t)*C(m-4+t,q-4+t),C(m,q)) if q+t>=4 else R(0)
                    for t in (0,1)]
        A,B,Z=map(vec,(c[i],c[j],m-c[a]))
        def det(v,w):return v[0]*w[1]-v[1]*w[0]
        return gram(a,4,1,det(Z,A)/det(B,Z),det(A,B)/det(B,Z))


    def move(i,j,h):
        parts=list(c)
        parts[i]-=h//2
        parts[j]+=h//2
        if sorted(parts)[:2] in ([4,8],[4,9],[5,7]):
            return phi(*parts)/f

    for i in range(3):yield 0,[sum(T(i,z,1) for z in range(3))-unit*b[i]]
    for i in (0,1):yield 0,[transfer(i,2,0)-F]
    yield 1,[gap]
    for i,j in combinations(range(3),2):
        for h in range(1,b[i],2):
            yield 1,[W(i,j,h)]
            yield 1,[Q(i,j,h)]

    def quad(dim,g):
        def ev(*indices):
            return g(*[indices.count(i) for i in range(dim)])
        diag=[ev(i) for i in range(dim)]
        return dim,[diag[i] if i==j else ev(i,j)-diag[i]-diag[j]
                    for i in range(dim) for j in range(i+1)]

    for h in range(1,5):
        if h%2:
            dim=2 if h==1 else 3
            yield dim,[M(i,j,h)*(1+(i!=j)) for i in range(dim) for j in range(i+1)]
        else:
            def score(t):
                return C(t,h//2)*C(m-t,h//2)
            def kernel(x,y):
                z=-R(score(k)*x+score(m-5-k)*y,score(5))
                v=[z,x,y]
                return sum(M(i,j,h)*(s*t) for i,s in enumerate(v) for j,t in enumerate(v))
            yield quad(2,kernel)
    for a in range(3):
        yield quad(2,lambda *x:gram2(a,*x))
        yield 1,[gram4(a)]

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

    center=[A-e*R(C(q,2),C(m,2)) for A,q in zip([u[0],u[1],d[2]],(5,k,5+k))]
    def P(v):
        return sum((x*t for x,t in zip(center,v,strict=True)),Sum())
    top=[R(q*(m-q),m-1) for q in c]
    def thin(x,y):
        return P((-(x*top[1]+y*top[2])/top[0],x,y))

    def sandwich(v,L):
        return sum(tr(i,j,h)*(x*y*z)
                   for i,x in v.items() if x for j,y in v.items() if y
                   for h,z in L.items() if z) or Sum()

    for a in range(3):
        i,j=sorted(set(range(3))-{a})
        def joint(x,y,z,w):
            s=R(x*C(c[i],2)+y*C(c[j],2),C(m-c[a],2))
            r=(top[i]*x+top[j]*y-s*top[a])/caps[a]
            t=thin(z,w)-e*s-center[0]*(r/top[0])
            q=C(b[i],2)*x+C(b[j],2)*y
            norm=upper(i,j,2,x,y)-gap*R(q*q,C(n-b[a],2))
            return norm*R(1,f)+times(t,u[i]*x+u[j]*y)*2+sandwich(t,d[a])
        yield quad(4,joint)
        yield quad(2,lambda *v:sandwich(thin(*v),u[a]))
        ops=[e*caps[a]-d[a],e*caps[a+3]-u[a],
             H[a]*(m+1-c[a])-u[a],(e-H[a])*(c[a]+1)-d[a]]
        for v in (i,j):
            r=move(v,a,2)
            if r:ops.append(d[a]*r-u[v])
        for op in ops:yield quad(3,lambda *v:sandwich(P(v),op))

    p=R(C(5+k,2),C(m,2))
    ctop=caps[2]
    edge=R(4)
    yield 1,[unit*((ctop-edge)*(ctop-p)**2+edge*p*p*C(n,2)-(2*edge*p+p*p)*C(2*(5+k),2))
             +times(d[2],d[2])*(edge+2*p)-sandwich(d[2],d[2])+100*(T(2,2,1)-unit*R(b[2]**2,n))]


def identity(k,m,weights):
    y=iter(weights)
    sums={}
    for d,rows in alternate(m,k):
        for row in rows:
            a=next(y)
            for i,z in row.items():sums[i]=sums.get(i,0)+a*z
    assert next(y,None) is None and not any(sums.values()),(k,m,[i for i,t in sums.items() if t][:4])
    return len(sums)

def check_block(vec,d,strict):
    # Symmetric, reverse pivot order. Scale out common factors after elimination.
    def element(i,j):return vec[max(i,j)*(max(i,j)+1)//2+min(i,j)]
    a=[[element(i,j) for j in range(d)] for i in range(d)]
    while a:
        p=a[-1][-1]
        if not p:
            assert not strict and not any(a[-1])
            a=[row[:-1] for row in a[:-1]]
            continue
        assert p>0
        a=[[p*x-row[-1]*a[-1][j] for j,x in enumerate(row[:-1])] for row in a[:-1]]
        if a:
            g=gcd(*(gcd(*row) for row in a))
            if g>1:a=[[x//g for x in row] for row in a]


def sign_checks(k,grid):
    # Rows in the binomial basis are the forward differences, starting at 400.
    sizes=[d for d,_ in alternate(400,k) if d]
    number=0
    for order in range(len(grid)):
        i=5
        for d in sizes:
            j=i+d*(d+1)//2
            check_block(grid[0][i:j],d,order==0)
            i=j
            number+=1
        assert i==len(grid[0])
        grid=[[y-x for x,y in zip(p,q,strict=True)] for p,q in zip(grid,grid[1:])]
    return number


def horner(p,n):
    v=0
    for t in reversed(p):v=n*v+t
    return v


def remainder(s):
    ratio=R(1261,100)+4*(s-1)
    cost=R(min(s,25)*(85+8*(s-1)),400)
    for t in range(1,14):
        assert ratio>0
        cost=cost*sum(1+R(s*(25-2*j),12*j) for j in range(t,13))/ratio
        ratio-=1+cost/t
    assert ratio>0
    return ratio


def main():
    with gzip.open(Path(__file__).with_name('tail58.json.gz'),'rt') as f:y=json.load(f)
    assert len(y)==199 and max(map(len,y))<=126
    print('unrounded minimum',float(min(remainder(s) for s in range(2,82))))
    grid=[[horner(p,x) for p in y] for x in range(400,600)]
    signs=sign_checks(8,grid[:126])
    zeros=sum(identity(8,x,weights) for x,weights in enumerate(grid,400))
    print(len(grid),'transfer nodes;',zeros,'coefficients;',signs,'forward difference blocks')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    main()
