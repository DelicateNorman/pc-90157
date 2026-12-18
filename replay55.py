"""Independent, standard-library replay in transfer weights and self purities."""
from fractions import Fraction as R
from functools import cache
import gzip
from math import comb as C, gcd, factorial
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


def alternate(m,parameters=None):
    r,k=5,5
    small=parameters is not None
    if small:caps=[R(*p) for p in parameters]
    if small:caps=[caps[0],caps[0],caps[1],caps[2],caps[2],caps[3]]
    n=2*m
    c=(r,k,m-r-k)
    b=tuple(2*i for i in c)



    @cache
    def W(i,j,s):
        i,j=0,2
        assert 0<=s<=10
        if s==0:return unit-sum(W(i,j,t) for t in range(1,b[i]+1))
        return Sum({(i,j,s):1})

    @cache
    def T(i,j,h):
        i,j=sorted((i,j))
        if i==1:i=0
        if j==1:j=0
        if i==j:
            t=min(h,b[i]-h)
            return Sum({(i,t):1}) if t else unit
        return sum(W(i,j,s)*sum((-1)**t*C(b[i]-s,t)*C(b[j]-s,t)*C(s,h-t)
                               for t in range(h+1)) for s in range(b[i]+1))

    def transfer(i,j,h,cross=False):
        # Remove h from i; cross uses both removals.
        a,d=b[i],b[j]
        if i==j or max(i,j)<2:
            return sum(T(i,j,s)*((-1)**s*C(s if cross else a-s,h)) for s in range(a+1))
        return sum(W(i,j,s)*(C(a-s,h-s)*C(a+d-s-h,a-s if cross else d-s)
                              *((-1)**s if cross else 1)) for s in range(min(d,h)+1))

    def Q(i,j,h):
        return sum(T(i,j,s)*R((-1)**(s-h)*C(s,h)**2,C(n-b[i]-b[j]+s+h+1,s-h))
                   for s in range(h,b[i]+1))

    @cache
    def M(i,j,h):
        return sum(T(i,j,h-s)*R((-1)**s*C(b[i]-h+s,s)*C(b[j]-h+s,s),
                               C(n-2*h+s+1,s)) for s in range(h+1))

    def compression(i,j,h):
        def q(v):return C(c[v],h//2)*C(m-c[v],h//2)
        return sum(M(a,z,h)*R(x*y,q(0)**2)
                   for a,x in ((0,-q(i)),(i,q(0))) for z,y in ((0,-q(j)),(j,q(0))))

    f=R(C(r+k,k)*C(m-r,k),C(m,k))
    F=transfer(1,0,0)
    gap=F-unit*f

    def gram(a,h,x,y,z):
        i,j=sorted(set(range(3))-{a})
        p=m-c[a]
        upper=transfer(i,j,h)*(x*x)+transfer(j,i,h)*(y*y)+transfer(i,j,h,True)*(2*x*y)
        d=C(2*p,h)
        q=x*C(b[i],h)+y*C(b[j],h)
        # Project off W first; add back the parallel component.
        upper=(upper-F*R(q*q,d))*R(1,f)+unit*R((q+z*d)**2,d)
        def hole(v):
            return sum(T(v,a,s)*((-1)**s*C(b[v]-s,b[v]-h)) for s in range(h+1))
        purity=sum(T(a,a,s)*choose(n-2*b[a],h-s) for s in range(h+1))
        lower=T(i,i,h)*(x*x)+T(j,j,h)*(y*y)+T(i,j,h)*(2*x*y)
        lower+=hole(i)*(2*z*x)+hole(j)*(2*z*y)+purity*(z*z)
        cap=R(C(p,h//2)*C(c[a]+h//2,h//2),C(m,h//2))
        if small and h==2:
            cap=caps[a]
        return upper-lower*R(1,cap)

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

    def occ(a):return sum(T(a,i,1) for i in range(3))-unit*b[a]

    yield 0,[occ(0)]
    yield 0,[occ(2)]
    yield 0,[transfer(0,2,0)-F]
    yield 1,[gap]
    if not small:
        for t in [1,3,5]:yield 1,[Q(0,0,t)]
        for t in [1,3,5,7,9]:
            if t not in (1,9):yield 1,[W(0,2,t)*C(n,10-t)]
            yield 1,[Q(0,2,t)]
        for v in (gram4(0),compression(2,2,2),gram2(0,1,0),compression(2,2,4),M(2,2,3)):
            yield 1,[v]
        return
    yield 1,[unit]
    for t in (1,3,5,7,9):
        yield 1,[Q(0,0,t)]
        yield 1,[W(0,2,t)]
        yield 1,[Q(0,2,t)]

    def quad(dim,g):
        def ev(*indices):
            return g(*[indices.count(i) for i in range(dim)])
        diag=[ev(i) for i in range(dim)]
        return dim,[diag[i] if i==j else ev(i,j)-diag[i]-diag[j]
                    for i in range(dim) for j in range(i+1)]

    yield 1,[M(0,0,1)]
    for h in range(2,5):yield 2,[M(0,0,h),M(0,2,h)*2,M(2,2,h)]
    yield quad(2,lambda *v:gram2(0,*v))
    yield 1,[gram4(0)]
    yield 1,[gram2(2,1,0)]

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
    e,u0,u1,d0=[Sum({i:1}) for i in (0,1,3,4)]
    u=[u0,u0,u1]
    h=(e+u0-d0)*R(1,2)
    H=[h,h,e-2*h]
    d=[d0,d0,4*h-e+u1]

    def P(v):
        return sum(w*x for w,x in zip([e,u0,u1,h],v,strict=True) if x) or Sum()

    def sandwich(v,L):
        return sum(tr(i,j,h)*(x*y*z)
                   for i,x in v.items() if x for j,y in v.items() if y
                   for h,z in L.items() if z) or Sum()

    for a in (0,2):
        i,j=sorted(set(range(3))-{a})
        def joint(x,y,*v):
            t=P(v)
            q=C(b[i],2)*x+C(b[j],2)*y
            norm=transfer(i,j,2)*(x*x)+transfer(j,i,2)*(y*y)+transfer(i,j,2,True)*(2*x*y)-gap*R(q*q,C(n-b[a],2))
            return norm*R(1,f)+times(t,u[i]*x+u[j]*y)*2+sandwich(t,d[a])
        if not a:yield quad(6,joint)
        else:yield quad(5,lambda x,*v:joint(x,0,*v))
        ops=[u[a],e*caps[a]-d[a],e*caps[a+3]-u[a],
             H[a]*(m+1-c[a])-u[a],(e-H[a])*(c[a]+1)-d[a]]
        if a:ops.append(d[a]*R(C(9,4)*C(m-5,4),C(m,4)*f)-u[0])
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



def replay(m,w,cs):
    total={}
    pos=count=0
    for dim,rows in alternate(m,w):
        y=cs[pos:pos+len(rows)]
        assert len(y)==len(rows)
        test_signs(dim,y)
        for x,r in zip(y,rows):
            for t,v in r.items():total[t]=total.get(t,0)+x*v
        pos+=len(y)
        count+=dim
    assert pos==len(cs) and not any(total.values()),(m,pos,len(cs),[i for i,v in total.items() if v][:4])
    return pos,count,len(total)


def values(table,u):
    return [sum(c*u**j for j,c in enumerate(row)) for row in table]

def newton(t):
    count=0
    for row in t[3:]:
        v=[sum(z*x**i for i,z in enumerate(row)) for x in range(len(row))]
        while v:
            assert v[0]>0
            count+=1
            v=[y-x for x,y in zip(v,v[1:])]
    return count


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    total=[0]*3
    with gzip.open(Path(__file__).with_name("mids55.jsonl.gz"),"rt") as f:
        for i,s in zip(range(28,479),f,strict=True):
            m,_,w,y=json.loads(s)
            assert m==i
            total=[u+v for u,v in zip(total,replay(m,w,y))]
    print('451 cases replayed',total)
    table=json.loads(Path(__file__).with_name('tail55.json').read_text())
    assert len(table)==20 and max(map(len,table))==52
    for u in range(99):
        assert replay(479+u,None,values(table,u))==(20,17,20)
    print('99 tail nodes;',newton(table),'positive differences')
