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


# Weights by sorted triple, independently listed in order of the middle entry.
excess={
    (3,9,23): 0,
    (3,9,24): 0,
    (3,9,25): 0,
    (3,9,26): 0,
    (3,9,27): 0,
    (3,10,18): 0,
    (3,10,19): 0,
    (3,10,20): 0,
    (3,10,21): 0,
    (3,10,22): 0,
    (3,10,23): 0,
    (3,10,24): 0,
    (3,10,25): 0,
    (3,10,26): 0,
    (3,11,15): 20,
    (3,11,16): 160,
    (3,11,17): 140,
    (3,11,18): 102,
    (3,11,19): 100,
    (3,11,20): 100,
    (3,11,21): 50,
    (3,11,22): 30,
    (3,11,23): 0,
    (3,11,24): 0,
    (3,11,25): 0,
    (3,12,14): 180,
    (3,12,15): 320,
    (3,12,16): 290,
    (3,12,17): 223,
    (3,12,18): 200,
    (3,12,19): 200,
    (3,12,20): 120,
    (3,12,21): 90,
    (3,12,22): 40,
    (3,12,23): 10,
    (3,12,24): 0,
    (3,13,13): 260,
    (3,13,14): 440,
    (3,13,15): 450,
    (3,13,16): 363,
    (3,13,17): 320,
    (3,13,18): 300,
    (3,13,19): 220,
    (3,13,20): 160,
    (3,13,21): 90,
    (3,13,22): 40,
    (3,13,23): 0,
    (3,14,14): 550,
    (3,14,15): 481,
    (3,14,16): 450,
    (3,14,17): 400,
    (3,14,18): 320,
    (3,14,19): 250,
    (3,14,20): 160,
    (3,14,21): 60,
    (3,15,15): 550,
    (3,15,16): 500,
    (3,15,17): 450,
    (3,15,18): 350,
    (3,15,19): 230,
    (3,16,16): 540,
    (3,16,17): 450,
    (3,16,18): 310,
    (3,17,17): 360,
}


def alternate(k,l,caps,weights):
    c=(3,k,l)
    m=sum(c)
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
        return factorial_product(parts)/factorial(m)
    def factorial_product(parts):
        return R(prod(factorial(m-a) for a in parts),prod(factorial(a) for a in parts))
    f=phi(*c)
    F=transfer(1,0,0)
    def weighted(parts):
        return phi(*parts)*R(100000+weights.get(tuple(sorted(parts)),0),100000)
    target=weighted(c)
    gap=F-unit*target

    def upper(i,j,h,x,y):
        return transfer(i,j,h)*(x*x)+transfer(j,i,h)*(y*y)+transfer(i,j,h,True)*(2*x*y)

    def gram(a,h,x,y,z):
        i,j=sorted(set(range(3))-{a})
        p=m-c[a]
        d=C(2*p,h)
        q=x*C(b[i],h)+y*C(b[j],h)
        g=upper(i,j,h,x,y)
        if h==6 and a:
            value=(g+F*(2*q*z+d*z*z))*R(1,f)
            charge=f
        else:
            value=(g-F*R(q*q,d))*R(1,target)+unit*R((q+z*d)**2,d)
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
        if min(parts)<=3:return weighted(parts)/target

    for i in range(3):yield 0,[sum(T(i,z,1) for z in range(3))-unit*b[i]]
    for i in (0,1):yield 0,[transfer(i,2,0)-F]
    yield 1,[gap]
    yield 1,[unit]
    for i,j in combinations(range(3),2):
        for h in range(b[i]+1):
            yield 1,[W(i,j,h)]
            yield 1,[Q(i,j,h)]
    for i,j in permutations(range(3),2):
        for h in (2,4,6):
            ratio=move(i,j,h)
            if ratio:
                for v in range(3):
                    if i==v and b[i]==h:continue
                    yield 1,[transfer(v,j,b[v]-h)*ratio-T(i,v,h)]

    def quad(dim,g):
        def ev(*indices):
            return g(*[indices.count(i) for i in range(dim)])
        diag=[ev(i) for i in range(dim)]
        return dim,[diag[i] if i==j else ev(i,j)-diag[i]-diag[j]
                    for i in range(dim) for j in range(i+1)]

    for h in range(1,7):
        d=3 if h>1 else 2
        yield d,[M(i,j,h)*(1+(i!=j)) for i in range(d) for j in range(i+1)]
    for a in range(3):
        if k==7 and m==161:yield quad(3,lambda *x:gram(a,2,*x))
        else:yield quad(2,lambda *x:gram2(a,*x))
        yield quad(3,lambda *x:gram(a,4,*x))
        if a:yield quad(2,lambda x,y:gram(a,6,0,x,y))
        else:yield 1,[gram(a,6,1,0,0)]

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
        return sum(w*x for w,x in zip([e,*u,H[0],H[1]],v,strict=True) if x) or Sum()

    def sandwich(v,L):
        return sum(tr(i,j,h)*(x*y*z)
                   for i,x in v.items() if x for j,y in v.items() if y
                   for h,z in L.items() if z) or Sum()

    for a in range(3):
        i,j=sorted(set(range(3))-{a})
        def joint(x,y,*v):
            t=P(v)
            q=C(b[i],2)*x+C(b[j],2)*y
            norm=upper(i,j,2,x,y)-gap*R(q*q,C(n-b[a],2))
            return norm*R(1,target)+times(t,u[i]*x+u[j]*y)*2+sandwich(t,d[a])
        yield quad(8,joint)
        ops=[u[a],e*caps[a]-d[a],e*caps[a+3]-u[a],
             H[a]*(m+1-c[a])-u[a],(e-H[a])*(c[a]+1)-d[a]]
        for v in (i,j):
            r=move(v,a,2)
            if r:ops.append(d[a]*r-u[v])
        for op in ops:yield quad(6,lambda *v:sandwich(P(v),op))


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


def replay(k,l,w,Y,weights):
    total=Sum()
    count=pos=0
    for dim,rows in alternate(k,l,[R(x,y) for x,y in w],weights):
        cs=Y[pos:pos+len(rows)]
        test_signs(dim,cs)
        for x,r in zip(cs,rows,strict=True):
            for t,v in r.items():total[t]=total.get(t,0)+x*v
        pos+=len(rows)
        count+=dim
    assert pos==len(Y) and not any(total.values()),(k,l,pos,len(Y),[i for i,v in total.items() if v][:4])
    return pos,count,len(total)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    pairs=[]
    sums=[0]*3
    with gzip.open(Path(__file__).with_name('six64.jsonl.gz'),'rt') as f:
        for line in f:
            k,l,v,w,Y=json.loads(line)
            pairs.append((3,k,l))
            stats=replay(k,l,w,Y,excess)
            sums=[x+y for x,y in zip(sums,stats,strict=True)]
    assert sorted(pairs)==sorted(excess) and len(pairs)==64
    print(len(pairs),'weighted identities in transfer coordinates:',sums)
