"""Exterior records and endpoint checks; integer and rational operations only."""
from fractions import Fraction as Q
from itertools import permutations
from math import comb as C
from random import Random
from split import matrix, mm, star, subsets
from integer import scale, conj, sgn, norm, inner, wedge, adjoint
from checkfourall import paired


def control(s,t,m,kind):
    n=2*m
    p=s+t
    rng=Random(100*m+10*s+t)
    def make(a,start):
        if kind=='trial':return paired(m,a)
        v={((1<<(2*a))-1)<<start:(2,-3)}
        if kind=='generic':
            for _ in range(14):
                I=sum(1<<i for i in rng.sample(range(n),2*a))
                v[I]=rng.randrange(-3,4),rng.randrange(-3,4)
        return v

    X,Y=make(s,0),make(t,2*s)
    Z=wedge(X,Y)
    g=norm(Z)
    full=(1<<n)-1
    V={full^i:scale(conj(z),sgn(i,full^i)) for i,z in Z.items()}
    assert g==norm(V)>0
    f=Q(C(p,s)*C(m-t,s),C(m,s))
    assert (Q(g,norm(X)*norm(Y))==f)==(kind=='trial')
    assert Q(g,norm(X)*norm(Y))<=f

    def trac(A,B,i):
        return norm(mm(star(matrix(A,i)),matrix(B,i)))
    T=[trac(X,Y,i) for i in range(2*s+1)]
    def val(d,h):
        return sum((-1)**i*C(d-i,h)*q for i,q in enumerate(T))
    assert g==val(2*t,0)
    for U,a in ((X,s),(Y,t),(V,m-p)):
        # Mixed hole trace, including the double-complement calculation when U=V.
        def H(i):
            return sum((-1)**o*C(2*a-o,i-o)*trac(U,V,o) for o in range(i+1)
                       if o<=2*min(a,m-p))
        assert H(4)==trac(U,Z,4)
    assert trac(Z,Z,4)==sum((-1)**i*C(2*p-i,4-i)*H(i) for i in range(5))

    cross=[0,0]
    a=b=0
    for I in subsets(n,4):
        e={I:(1,0)}
        B=wedge(adjoint(e,X),Y)
        D=wedge(X,adjoint(e,Y))
        a+=norm(B)
        b+=norm(D)
        re,im=inner(B,D)
        cross[0]+=re
        cross[1]+=im
    assert a==val(2*s,4) and b==val(2*t,4)
    x=sum((-1)**i*C(i,4)*q for i,q in enumerate(T))
    assert cross==[x,0]
    if kind=='generic':
        assert x!=sum(C(i,4)*q for i,q in enumerate(T))
    else:
        u=(1,-Q(C(s,3)*t,s*C(t,3)),Q(C(s,3)*(t-s),s*C(p,3)))
        z=u[2]
        d=(C(2*s,4),C(2*t,4),C(2*p,4))
        top=Q(a+2*u[1]*x+b*u[1]**2,g)+z*(2*d[0]+2*u[1]*d[1]+z*d[2])
        cap=Q(C(p,2)*C(m-p+2,2),C(m,2))
        U=(X,Y,Z)
        bottom=sum(u[i]*u[j]*Q(trac(A,B,4),norm(A)*norm(B))
                   for i,A in enumerate(U) for j,B in enumerate(U))
        assert top*cap>=bottom
        if kind=='trial':
            assert top*cap==bottom
            if s!=t:assert top>0
    print(kind,(s,t,m-p),'four-index cross',x,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    for s,t in [(3,4),(3,5),(4,4)]:
        for m in (s+t+1,12,13,14,15,21,22,23,24,25,26,27,28,29,100,1000):
            f=Q(C(s+t,s)*C(m-t,s),C(m,s))
            for a,b,c in permutations((s,t,m-s-t)):
                assert f==Q(C(a+b,a)*C(a+c,a),C(m,a))
        for kind in ('generic','stationary','trial'):
            control(s,t,s+t+1,kind)
    control(4,5,10,'trial')
