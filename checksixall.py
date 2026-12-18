"""Direct Gaussian-integer controls for the six-form argument."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb as C
from random import Random
from split import matrix,mm,star
from integer import scale,conj,sgn,norm,inner,wedge,adjoint
from checkfourall import paired


def check(m,trial):
    N=2*m
    b=N-12
    allbits=(1<<N)-1
    def dual(X):return {allbits^v:scale(conj(c),sgn(v,allbits^v)) for v,c in X.items()}
    if trial:
        X=paired(m,3)
    else:
        rng=Random(m)
        X={63:(3,4),63<<6:(2,-1)}
        if m>=9:X[63<<12]=(-3,5)
        for i in range(10):
            v=sum(1<<j for j in rng.sample(range(N),6))
            X[v]=rng.randrange(-4,5),rng.randrange(-4,5)
    Z=wedge(X,X)
    Y=dual(Z)
    g=norm(Z)
    h=norm(X)
    assert g and g==norm(Y)
    assert norm(adjoint(X,Y))==norm(wedge(X,Z))
    H6=norm(adjoint(X,Y))
    H5=sum(norm(adjoint(adjoint({1<<i:(1,0)},X),Y)) for i in range(N))
    assert H5==2*H6 and (trial or m<9 or H5!=H6)
    if m<9:assert H5==H6==0
    E=[{(1<<i)+(1<<j):(1,0)} for i,j in combinations(range(N),2)]
    W=[adjoint(u,dual(X)) for u in E]
    B=[wedge(adjoint(u,X),Y) for u in E]
    U=matrix(X,2);U=mm(U,star(U))
    D=matrix(dual(X),2);D=mm(D,star(D))
    rho=matrix(X,1);rho=mm(rho,star(rho))
    p=Q(norm(rho),h*h)
    q=Q(norm(U),h*h)
    assert Q(inner(U,D)[0],h*h)==15-5*p+q
    assert Q(norm(D),h*h)==C(N,2)-12*(N-1)+66+(N-12)*p+q
    if trial:
        assert g==C(m,6)*400
        assert Q(norm(wedge(X,Y)),h*g)==Q(g,h*h)
        assert sum(inner(l,r)[0] for l,r in zip(W,B))==15*g
        d=C(N-6,2)
        alpha=Q(6,(m-3)*(m-4))
        r=Q(4*(m-3),m)
        vv=Q(sum(map(norm,B))*h**2,g**2*h)
        diff=vv-30*alpha+d*alpha*alpha
        charge=q-2*alpha*(15-5*p+q)+alpha**2*Q(norm(D),h*h)
        assert r*diff==charge and charge>0
    print(m,'trial' if trial else 'complex',H5,H6)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    for m in (7,8,9,10):check(m,False)
    for m in (7,8,9):check(m,True)
