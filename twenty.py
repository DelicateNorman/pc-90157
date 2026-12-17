"""Independent determinant and operator checks for twenty.md (exact integers)."""
from itertools import combinations
from random import Random
from fractions import Fraction as Q
from integer import norm, inner, wedge, adjoint, plus, scale
from split import subsets, lin, mm
from six import basis, density

pairs=[3<<(2*i) for i in range(10)]
def eye(j):
    return {(I,I):(1,0) for I in combinations(range(20),j)}

def lift(A,down=False):
    B={}
    for (I,J),v in A.items():
        for i in range(20):
            if (i in I)!=down or (i in J)!=down:continue
            x,y=tuple(sorted(set(I)^{i})),tuple(sorted(set(J)^{i}))
            plus(B,(x,y),scale(v,(-1)**sum(j<i for j in I+J)))
    return B

def purity(X):
    N=norm(X)
    R=[density(X,j) for j in range(4)]
    v,p,q=[Q(norm(A),N*N) for A in R[1:]]
    v-=Q(9,5)
    # Subtract the lower levels and check that the exact remainders contract to zero.
    A=lin((10,R[1]),(-3*N,eye(1)))
    DA=lift(A)
    B=lin((3420,R[2]),(-270*N,eye(2)),(-95,DA))
    assert not lift(B,True)
    D2=lift(DA)
    DB=lift(B)
    assert norm(DA)==18*norm(A) and norm(D2)==4*153*norm(A)
    assert norm(DB)==16*norm(B) and inner(DB,D2)==(0,0)
    # Denominators: 57 for the mean, 306 for D^2 A, 13680 for DB.
    m=232560
    E=lin((m,R[3]),(-m//57*N,eye(3)),(-m//306,D2),(-m//13680,DB))
    assert not lift(E,True)
    assert q-Q(400,1140)-Q(100,153)*v-(p-Q(225,190)-Q(25,18)*v)==Q(norm(E),(m*N)**2)
    F=Q(norm(wedge(X,X)),N*N)
    assert F==2-2*(Q(9,5)+v)+2*p-q
    total=sum(norm(wedge(adjoint(basis(g),X),X)) for g in subsets(20,2))
    assert Q(total,N*N)==Q(9,5)-4*v+p+3*F
    print("squared norm, occupation variance, purity",F,v,p)
    return F,R[2]

def weighted(A,r):
    g={i:(v,0) for i,v in zip(pairs,r)}
    S=sum(r)
    charge=0
    for I,(a,b) in A.items():
        W=sum(v for i,v in zip(pairs,r) if i&I==i)
        V=sum(v*v for i,v in zip(pairs,r) if i&I==i)
        charge+=(a*a+b*b)*((S-W)*W+V)
    val=norm(adjoint(g,A))
    assert val<=charge
    return charge-val

def run():
    P=lambda b:{sum(J):(1,0) for J in combinations(pairs,b)}
    X,Z=P(3),P(4)
    F,M=purity(X)
    assert F==Q(35,6)==Q(norm(wedge(X,Z)),norm(X)*norm(Z))
    I=eye(2)
    assert not mm(lin((1,M),(-288,I)),lin((1,M),(-8,I)))
    assert mm(lin((1,M),(-288,I)),lin((1,M),(-9,I)))
    assert weighted(X,[1]*10)==weighted(Z,[1]*10)==0
    rng=Random(334)
    A,B=[{I:(rng.randrange(-3,4),rng.randrange(-3,4))
          for I in rng.sample(subsets(20,k),90)} for k in (6,8)]
    assert purity(A)[0]<F
    for r in ([0,1,0,2,1,0,2,2,1,3],[1]*10):
        print("weighted slacks",weighted(A,r),weighted(B,r))
    assert weighted(basis(sum(1<<(2*i) for i in range(6))),[1]*10)==0
    print("both paired cuts, shifted eigenvalue control and single occupations checked")

if __name__=="__main__":
    run()
