"""Exact determinant checks of the moments, transfer, and paired maxima in 22 orbitals."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb, lcm
from random import Random
from integer import norm, wedge, inner, adjoint, plus, scale
from split import subsets, lin
from six import density, basis, phase

pairs = [3<<(2*i) for i in range(11)]
directions = subsets(22,2)
phases = [(1,0),(0,1),(-1,0),(0,-1)]
def paired(j):
    return {sum(pairs[i] for i in I):phases[sum(I)%4]
            for I in combinations(range(11),j)}

def lift(A,down=False):
    B={}
    for (I,J),v in A.items():
        for i in range(22):
            if (i in I)!=down or (i in J)!=down:continue
            x,y=tuple(sorted(set(I)^{i})),tuple(sorted(set(J)^{i}))
            plus(B,(x,y),scale(v,(-1)**sum(j<i for j in I+J)))
    return B

def eye(j):
    return {(I,I):(1,0) for I in combinations(range(22),j)}

def diagonal(Y):
    N=norm(Y)
    R=[density(Y,i) for i in range(4)]
    a,p,q=[Q(norm(r),N*N) for r in R[1:]]
    v=a-Q(32,11)
    # Clear the denominators of each traceless component separately.
    A=lin((11,R[1]),(-4*N,eye(1)))
    DA=lift(A)
    f=lcm(231,220)
    B=lin((f,R[2]),(-28*(f//231)*N,eye(2)),(-7*(f//220),DA))
    assert not lift(B,True)
    D2=lift(DA)
    DB=lift(B)
    assert norm(DA)==20*norm(A) and norm(D2)==4*190*norm(A)
    assert norm(DB)==18*norm(B) and inner(DB,D2)==(0,0)
    m=lcm(1540,380*11,3*f)
    E=lin((m,R[3]),(-56*(m//1540)*N,eye(3)),(-21*(m//4180),D2),(-m//(3*f),DB))
    assert not lift(E,True)
    assert q-Q(56**2,1540)-Q(441,190)*v-2*(p-Q(784,231)-Q(49,20)*v)==Q(norm(E),(m*N)**2)
    F=Q(norm(wedge(Y,Y)),N*N)
    def term(g):
        return norm(wedge(adjoint(g,Y),Y))
    S=sum(term(basis(i)) for i in directions)
    # A complex unitary mix; there is one unpaired direction.
    S2=sum(term({i:(3,0),j:(0,4)})+term({i:(0,4),j:(3,0)})
           for i,j in zip(directions[::2],directions[1::2]))
    assert S2+25*term(basis(directions[-1]))==25*S
    assert Q(S,N*N)==16-9*a+4*p-q+6*F and q>0
    print("344: F, variance, S, remainder",F,v,Q(S,N*N),Q(norm(E),(m*N)**2))
    return F

def mixed(X,Y,b):
    n=norm(X)*norm(Y)
    T=[]
    for j in range(5):
        r,i=inner(density(X,j),density(Y,j))
        assert not i
        T.append(Q(r,n))
    _,t,p,r,B=T
    assert B==Q(norm(adjoint(X,Y)),n)>0 and 16*B<=(26-2*b)*r
    assert adjoint(X,Y)!=adjoint(X,Y,True)
    S=Q(sum(norm(wedge(X,adjoint(basis(i),Y))) for i in directions),n)
    F=Q(norm(wedge(X,Y)),n)
    assert F==1-t+p-r+B
    expected=18-11*t+5*p-4*B+10*F if b==4 else 12-7*t+3*p-2*B+3*F
    assert S==expected and S!=expected+4*B
    print("mixed b",b,"F, S, B, removal slack",F,S,B,(26-2*b)*r-16*B)
    return F

def examples():
    rng=Random(90157)
    def sparse(j):
        return {sum(1<<i for i in rng.sample(range(22),j)):
                (rng.randrange(-4,5),rng.randrange(-4,5)) for _ in range(79)}
    Y=sparse(8)
    assert diagonal(Y)<Q(245,33)
    phase(Y,lin((1,sparse(8)),(1,Y)))
    for b in (4,3):
        X=sparse(4)
        Z=lin((1,sparse(2*b)),(1,wedge(X,basis((1<<(2*b-4))-1))))
        assert mixed(X,Z,b)<5
    print("sparse complex checks including second variation passed")

def extremizers():
    for a,b,c,F in [(3,4,4,Q(245,33)),(2,4,5,Q(63,11)),(2,3,6,Q(56,11)),(3,3,5,Q(224,33))]:
        X,Y,Z=map(paired,(a,b,c))
        for A,B in [(X,Y),(X,Z),(Y,Z)]:
            assert norm(wedge(A,B))==F*norm(A)*norm(B)
        if a==2:assert mixed(X,Y,b)==F
        if b==c:assert diagonal(Y)==F
        for g in [basis(i) for i in directions]+[paired(1)]:
            k=wedge(g,X)
            for A,B in [(Y,Z),(Z,Y)]:
                assert norm(wedge(k,B))*norm(A)==F*norm(adjoint(g,A))*norm(X)*norm(B)
            if b==c:
                assert 2*norm(wedge(k,Y))<=F*(norm(k)*norm(Y)+sum(v*v for v in inner(Y,k)))
        rows={sum(T) for T in combinations(pairs,b)}
        YZ={i:{j for j in Z if not i&j} for i in rows}
        assert all(len(v)==comb(11-b,c) for v in YZ.values())
        assert all(sum(j in v for v in YZ.values())==comb(11-c,b) for j in Z)
        reached={next(iter(rows))}
        while reached!=rows:
            cols=set.union(*(YZ[i] for i in reached))
            larger={i for i in rows if YZ[i]&cols}
            assert reached<larger
            reached=larger
        print((a,b,c),"all cuts, transfers on 232 directions; paired block",len(rows),len(Z),"connected")

if __name__=="__main__":
    examples()
    extremizers()
