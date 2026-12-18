"""Numerical cross-checks of the rational thresholds, and exact exterior controls."""
from decimal import Decimal as D, localcontext
from math import comb as C,prod
from pathlib import Path
from fractions import Fraction as R
from random import Random
from itertools import permutations
import json
from integer import sgn,scale,conj,adjoint,norm,wedge,inner
from split import matrix,star,mm,subsets


def gaps(m,u):
    sigma,*values=[D(v)/10**6 for v in u]
    ks=(4,5,m-9)
    odds=[D(i)/(m-i) for i in ks]
    g=[D(C(i,2))/C(m-i,2) for i in ks]
    yield sigma-(1+(1-8*prod(odds)).sqrt())/2
    a=sum(g[i]*g[i-1] for i in range(3))
    b=2*prod(g)
    x=1+a+b
    for _ in range(40):
        x-=(x**3-a*x-b)/(3*x*x-a)
    assert abs(x**3-a*x-b)<D('1e-63')
    yield sigma-x
    for i,q in enumerate(ks):
        eta,d=values[i],values[3+i]
        rho=(odds[i-1]*odds[i-2]).sqrt()
        yield eta+2*((eta-rho)/(1-rho)).sqrt()-3*sigma/(2-sigma)
        L=(((q+1)*(m-q)-m*(1-eta**2))/d).sqrt()
        if i<2:
            T=(q*(1-d/(q+1))).sqrt()
            yield L-2*T*(1+1/D(q))
            yield d-(1+L*T-(1+1/D(q))*T*T)
        else:
            P=(9-d)/8
            T=(9*P).sqrt()
            yield L-2*T
            yield d-(L*T-T*T+P)


def pivots(m):
    f=R(126*C(m-5,4),C(m,4))
    for a,b,c in permutations((4,5,m-9)):
        assert f==R(C(a+b,a)*C(a+c,a),C(m,a))
    for a in (4,5,m-9):
        q=m-a
        # Cap for a six-form on 2q particles agrees with the low-degree pair.
        k=min(a,q-3)
        assert k in (4,5,6)
        assert R(C(q,3)*C(a+3,3),C(m,3))==R(C(k+3,k)*C(m-3,k),C(m,k))

def direct(seed):
    n=20
    rand=Random(seed)
    def sample(k,offset):
        v={((1<<k)-1)<<offset:(1,-2)}
        for _ in range(13):
            I=sum(1<<i for i in rand.sample(range(n),k))
            v[I]=rand.randint(-4,4),rand.randint(-4,4)
        return v
    X,Y=sample(8,0),sample(10,8)
    # Include a common eight-set so that all three cross coefficients matter.
    Y[1023]=(3,-1)
    t=[norm(mm(star(matrix(X,i)),matrix(Y,i))) for i in range(9)]
    assert norm(wedge(X,Y))==sum((-1)**i*c for i,c in enumerate(t))
    L=H=A=B=0
    for mask in subsets(n,6):
        unit={mask:(1,0)}
        U=wedge(adjoint(unit,X),Y)
        V=wedge(X,adjoint(unit,Y))
        L+=norm(U)
        H+=norm(V)
        x,y=inner(U,V)
        A+=x
        B+=y
    assert L==sum((-1)**i*C(8-i,6)*c for i,c in enumerate(t))
    assert H==sum((-1)**i*C(10-i,6)*c for i,c in enumerate(t))
    assert B==0 and A==t[6]-7*t[7]+28*t[8]
    assert min(t[6:])>0 and A!=t[6]+7*t[7]+28*t[8]
    print('order-six controls',seed,L,H,A)


def complement(m):
    rng=Random(71*m)
    pairs=[3<<(2*i) for i in range(m)]
    weights=[rng.randint(0,7) for i in range(m)]
    g={p:(w,0) for p,w in zip(pairs,weights)}
    allbits=(1<<(2*m))-1
    Z={}
    for size in (9,8,6):
        for _ in range(32):
            ordered=rng.sample(pairs,18-size)
            I=sum(ordered[:size])+sum(p//3*rng.choice((1,2)) for p in ordered[size:])
            Z[I]=rng.randint(-5,5),rng.randint(-7,7)
    V={allbits^i:scale(conj(c),sgn(i,allbits^i)) for i,c in Z.items()}
    y=p=0
    for I,(a,b) in Z.items():
        for pair,w in zip(pairs,weights):
            mass=(a*a+b*b)*(I&pair).bit_count()
            y+=mass*w
            p+=mass*w*w
    y=R(y,2*norm(Z))
    p=R(p,2*norm(Z)*norm(g))
    assert norm(adjoint(g,Z))==norm(wedge(g,V))
    d=R(norm(adjoint(g,Z)),norm(Z)*norm(g))
    e=R(norm(wedge(g,Z)),norm(Z)*norm(g))
    assert e-d==1-2*p and d<=9-8*p
    assert y*y<=9*p*norm(g) and d<=(sum(weights)*y-y*y)/norm(g)+p
    assert e-d!=2*p-1
    print('complement',m,'pairs, d =',d,'p =',p)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    with localcontext() as ctx:
        ctx.prec=80
        with Path(__file__).with_name('fin45.jsonl').open() as f:
            values=[]
            for m,line in zip(range(28,320),f,strict=True):
                j,u,_=json.loads(line)
                assert j==m
                values.extend(gaps(j,u))
            assert min(values)>D('1e-10')
            print(len(values),'threshold margins, minimum',min(values))
    for m in (28,29,100,280,319,320,321,473,500,1000):pivots(m)
    for m in (12,28,75):complement(m)
    for seed in (7,35):direct(seed)
