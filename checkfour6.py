"""Direct exterior-product controls, without symbolic polynomial arithmetic."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb
from random import Random
from integer import norm,inner,adjoint,wedge,scale
from split import matrix,mm,star,subsets


def check(m,paired):
    N=2*m
    rng=Random(m)
    def sample(k):
        if paired:
            return {sum(3<<(2*j) for j in t):(1,0) for t in combinations(range(m),k)}
        return {sum(1<<j for j in rng.sample(range(N),2*k)):
                (rng.randrange(-5,6),rng.randrange(-5,6)) for _ in range(25)}
    X,Y=sample(2),sample(3)
    Z=wedge(X,Y)
    F=norm(Z)
    assert F>0
    T=[norm(mm(star(matrix(X,i)),matrix(Y,i))) for i in range(5)]
    vec=[{mask:(1,0)} for mask in subsets(N,2)]
    A=[adjoint(g,X) for g in vec];B=[adjoint(g,Y) for g in vec]
    L=[wedge(a,Y) for a in A];R=[wedge(X,b) for b in B]
    def S(r,b):return sum((-1)**i*comb(b-i,r)*v for i,v in enumerate(T))
    assert F==S(0,6)
    assert sum(map(norm,L))==S(2,4) and sum(map(norm,R))==S(2,6)
    v=tuple(sum(x) for x in zip(*(inner(l,r) for l,r in zip(L,R))))
    assert v==(T[2]-3*T[3]+6*T[4],0)
    if paired:
        f=Q(10*(m-3)*(m-4),m*(m-1))
        assert Q(F,norm(X)*norm(Y))==f
        W=[adjoint(g,Z) for g in vec]
        for a,b,U in ((L,A,X),(R,B,Y)):
            for i,w in enumerate(W):
                for j,z in enumerate(a):
                    assert scale(inner(w,z),norm(U))==scale(inner(b[i],b[j]),F)
        assert sum(map(norm,W))==45*F
        for k,U in [(2,X),(3,Y),(5,Z)]:
            G=matrix(U,2)
            U2=mm(G,star(G))
            high=Q(k*(m+1-k),m)
            low=Q(k*(k-1),m*(m-1))
            for I,J in combinations(range(N),2):
                for K,L1 in combinations(range(N),2):
                    want=low*int((I,J)==(K,L1))
                    if I%2==K%2==0 and I+1==J and K+1==L1:want+=(high-low)/m
                    assert U2.get(((I,J),(K,L1)),(0,0))==(want*norm(U),0)
        print(m,'paired trace 210, value',f)
    else:
        assert T[3]>0 and v[0]!=T[2]+3*T[3]+6*T[4]
        print(m,'complex cross term',v[0])


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    for m in (6,7,8):check(m,True)
    for m in (7,8,28):check(m,False)
