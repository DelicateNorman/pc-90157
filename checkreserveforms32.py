"""Exact complex examples for the projected recursion and band checks."""
from itertools import combinations
from fractions import Fraction as Q
from random import Random
from integer import wedge, adjoint, mult, plus, add, scale, conj, inner, norm
from split import lin
from checkchordforms32 import example,gram


def perp(x,y):
    a=inner(x,y)
    return norm(x)-Q(mult(conj(a),a)[0],norm(y))


def trial(k,seed):
    # A small rational rotation of the equal pair weights on nine pairs.
    rng=Random(seed)
    m=9
    P=[3 << (2*i) for i in range(m)]
    w=[Q(359,1203),Q(439,1203)]+[Q(1,3)]*7
    g={p:(x,0) for p,x in zip(P,w)}
    h={p:(rng.randrange(-3,4),rng.randrange(-3,4)) for p in P}
    f=inner(g,h)
    h={p:add(h[p],scale(f,-x)) for p,x in zip(P,w)}
    assert norm(g)==1 and inner(g,h)==(0,0)

    def sets(j):return [sum(t) for t in combinations(P,j)]
    Y={i:(1000+rng.randrange(-8,9),rng.randrange(-8,9)) for i in sets(k)}
    V=adjoint(g,Y)
    W=adjoint(g,V)
    c=Q(m,m-k+1)
    d=Q(m,m-k+2)
    B=norm(V)
    C=norm(W)
    def cap(j):return Q(j*(m-j+1),m)
    assert C/B>cap(k-2)
    assert 0<=cap(k-1)-C/B<=(cap(k)-Q(B,norm(Y)))*Q(m-k+2,m-k)
    a={p:scale(conj(h[p]),x*x) for p,x in zip(P,w)}
    T=wedge(a,W)
    projected=perp(T,V)/C
    assert projected>0 and projected<=norm(a)+perp(adjoint(a,V),W)/B
    assert adjoint(g,adjoint(a,V))==adjoint(a,W)
    U={}
    Q0={}
    err=err2=0
    for J in sets(k-1):
        for p,x in zip(P,w):
            if not J&p:
                residual=add(Y[J|p],scale(V[J],-c*x))
                plus(U,J,mult(conj(h[p]),residual))
                err+=norm({J:residual})
            else:
                residual=add(V[J],scale(W[J^p],-d*x))
                plus(Q0,J,scale(mult(conj(h[p]),residual),x))
                err2+=norm({J:residual})
    assert norm(U)<=norm(h)*err
    assert norm(Q0)<=max(w)**2*norm(h)*err2
    actual=adjoint(h,Y)
    assert actual==lin((1,U),(-c,Q0),(-c*d,T))
    assert actual!=lin((1,U),(-c,Q0),(-c*d,wedge({p:conj(x) for p,x in a.items()},W)))
    assert perp(actual,V)>0
    return len(Y),len(V),len(W)


def check_unrestricted(m):
    # The excess proof for a general unit vector (cap C, no nonpairing premise).
    C=16-Q(240,m)
    A=Q(1)
    B=Q(0)
    p=Q(1)
    for i in range(2,17):
        A+=p
        B+=p*Q(32-2*i,i)
        p*=1-Q(2*i+2,i*(m-15+i))
    for s in range(2,100):
        q=Q(1,4)/(C-1)+Q(s-1,16)
        assert A+(B+Q(30*(s-1),s))*q<C+5*(s-1)
    return 98


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    n=g=a=0
    for m in range(100,131):
        a+=check_unrestricted(m)
        for h in (600,800,1000,1200,1400,1600,1800,2000,2500):
            example(m,h)
            n+=1
        for h,x in ((800,20),(1000,24),(1200,28),(1400,32),(1600,37),(1800,42),(2000,51),(2500,51)):
            gram(m,h,Q(x,10))
            g+=1
    print('endpoints, perturbations, complex Grams, gap violations, unrestricted counts',n,2*n,g,g,a)
    for k in (2,3,4):
        results=[trial(k,1000*k+i) for i in range(6)]
        print('degree, cases, three support sizes',2*k,len(results),results[0])
