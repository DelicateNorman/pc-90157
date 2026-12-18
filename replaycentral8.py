"""Independent, standard-library replay in transfer weights and self purities."""
from fractions import Fraction as R
from functools import cache
from itertools import permutations, combinations
import gzip
from math import comb as C, prod, factorial, gcd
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


def excess_test(q,m,bound,threshold):
    # Sum out the word recursion directly for each possible number of spikes.
    def chord(v):
        w=1/(2*v-1)
        return (w+3*w*w)/2
    assert 1<threshold<bound
    factors=[1-R(2+R(2,t),m-q+t+1) for t in range(1,q+1)]
    assert min(factors)>0
    paths=[prod(factors[:i]) for i in range(q)]
    a=sum(paths)
    b=sum(2*x*R(q-j,j) for j,x in enumerate(paths,1))
    for s in range(2,1+int(C(2*q,2)/threshold)):
        e=chord(bound)+(s-1)*chord(threshold)
        assert a+b*e<bound+(s-1)*threshold


def alternate(k,limit,caps,h0):
    c=(4,k,k)
    m=sum(c)
    n=m*2
    b=tuple(x*2 for x in c)

    @cache
    def W(i,j,s):
        i,j=sorted((min(i,1),min(j,1)))
        assert i!=j
        if s==0:return unit-sum(W(i,j,t) for t in range(1,b[i]+1))
        return Sum({(i,j,s):1})

    @cache
    def T(i,j,h):
        i,j=sorted((min(i,1),min(j,1)))
        if i==j:
            t=min(h,b[i]-h)
            return Sum({(i,t):1}) if t else unit
        return sum(W(i,j,s)*sum((-1)**t*C(b[i]-s,t)*C(b[j]-s,t)*C(s,h-t)
                               for t in range(h+1)) for s in range(b[i]+1))

    def transfer(i,j,h,cross=False):
        # Remove h from i; cross uses both removals.
        i,j=min(i,1),min(j,1)
        a,d=b[i],b[j]
        if i==j:
            return sum(T(i,j,s)*((-1)**s*C(s if cross else a-s,h)) for s in range(a+1))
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
        return factorial_product(parts)/factorial(m)
    def factorial_product(parts):
        return R(prod(factorial(m-a) for a in parts),prod(factorial(a) for a in parts))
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
        if h==8 and a:
            value=(g+F*(2*q*z+d*z*z))*R(1,f)
            charge=f
        else:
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
        if min(parts)<=3:return phi(*parts)/f

    for i in (0,1):yield 0,[T(i,0,1)+T(i,1,1)*2-unit*b[i]]
    yield 0,[transfer(1,1,0)-F]
    yield 1,[gap]
    yield 1,[unit]
    weights=[]
    for j in range(2*k+1):
        v=transfer(1,1,j)
        for t,w in enumerate(weights):
            v-=w*(C(2*k-t,j-t)*C(4*k-t-j,2*k-t))
        w=v*R(1,C(4*k-2*j,2*k-j))
        weights.append(w)
        if j%2==0:yield 1,[w]
        else:assert not any(w.values())
    assert not any((sum(weights)-unit).values())
    for h in range(9,limit+1):yield 1,[M(1,1,h)]
    for h in range(9):
        yield 1,[W(0,1,h)]
        yield 1,[Q(0,1,h)]
    for h in (2,4,6,8):
        for i in (0,1):
            if i==0 and h==8:continue
            yield 1,[transfer(i,1,b[i]-h)*move(0,1,h)-T(0,i,h)]
    u=caps[3]
    x=R(h0,1000)*u
    excess_test(k,m,u,x)
    mean=R(b[1]*(b[1]-1),n*(n-1))
    const=(u-x)*(u-mean)**2-mean**2*(mean+x)*C(n,2)
    cube=Sum({('c',2,2,2):1})
    yield 1,[unit*const+T(1,1,2)*(x+2*mean)-cube]

    def quad(dim,g):
        def ev(*indices):
            return g(*[indices.count(i) for i in range(dim)])
        diag=[ev(i) for i in range(dim)]
        return dim,[diag[i] if i==j else ev(i,j)-diag[i]-diag[j]
                    for i in range(dim) for j in range(i+1)]

    yield 1,[M(0,0,1)]
    for h in range(2,9):yield 2,[M(0,0,h),M(0,1,h)*2,M(1,1,h)]
    for a in (0,1):
        if not a:yield 1,[gram2(0,1,0)]
        else:yield quad(2,lambda *v:gram2(1,*v))
        for h in (4,6):
            if a:yield quad(3,lambda *v:gram(a,h,*v))
            else:yield quad(2,lambda x,y:gram(0,h,x,0,y))
        if a:yield quad(2,lambda x,y:gram(a,8,0,x,y))
        else:yield 1,[gram(0,8,1,0,0)]

    # Cubics in I, the two U's and D_0.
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
    e,u0,u1,d0=[Sum({i:1}) for i in (0,1,2,4)]
    u=[u0,u1,u1]
    h=(e+u0-d0)*R(1,2)
    H=[h,(e-h)*R(1,2)]
    d=[d0,h+u1]

    def P(v):
        return sum(w*x for w,x in zip([e,u0,u1,h],v,strict=True) if x) or Sum()

    def sandwich(v,L):
        return sum(tr(i,j,h)*(x*y*z)
                   for i,x in v.items() if x for j,y in v.items() if y
                   for h,z in L.items() if z) or Sum()

    for a in (0,1):
        i,j=sorted(set(range(3))-{a})
        def joint(x,y,*v):
            t=P(v)
            q=C(b[i],2)*x+C(b[j],2)*y
            norm=upper(i,j,2,x,y)-gap*R(q*q,C(n-b[a],2))
            return norm*R(1,f)+times(t,u[i]*x+u[j]*y)*2+sandwich(t,d[a])
        if a:yield quad(6,joint)
        else:yield quad(5,lambda x,*v:joint(x,0,*v))
        ops=[u[a],e*caps[a]-d[a],e*caps[a+2]-u[a],
             H[a]*(m+1-c[a])-u[a],(e-H[a])*(c[a]+1)-d[a]]
        if a:ops.append(d[a]*move(0,a,2)-u[0])
        for op in ops:yield quad(4,lambda *v:sandwich(P(v),op))


def test_signs(d,vec):
    if not d:return
    if d==1:
        assert vec[0]>0
        return
    # Integer scaled Schur complement, with content removed after each step.
    h=iter(vec)
    A=[[0]*d for _ in range(d)]
    for i in range(d):
        for j in range(i+1):A[i][j]=A[j][i]=next(h)
    while A:
        p=A[-1][-1]
        assert p>0
        A=[[p*x-a[-1]*A[-1][j] for j,x in enumerate(a[:-1])] for a in A[:-1]]
        if A:
            common=gcd(*(gcd(*r) for r in A))
            if common>1:A=[[x//common for x in r] for r in A]


def replay(k,limit,w,h0,Y):
    total=Sum()
    count=pos=0
    for dim,rows in alternate(k,limit,[R(x,y) for x,y in w],h0):
        cs=Y[pos:pos+len(rows)]
        test_signs(dim,cs)
        for x,r in zip(cs,rows,strict=True):
            for t,v in r.items():total[t]=total.get(t,0)+x*v
        pos+=len(rows)
        count+=dim
    assert pos==len(Y) and not any(total.values()),(k,limit,pos,len(Y),[i for i,v in total.items() if v][:4])
    return pos,count,len(total)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    sums=[0]*3
    with Path(__file__).with_name('central8.jsonl').open() as f:
        for i,line in zip(range(12,37),f,strict=True):
            k,limit,v,w,h0,Y=json.loads(line)
            assert i==k
            stats=replay(k,limit,w,h0,Y)
            sums=[x+y for x,y in zip(sums,stats,strict=True)]
    print('25 identities in self purities:',sums)
