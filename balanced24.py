"""Exact determinant checks of the moments and paired maximum in 24 orbitals."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb, lcm
from integer import norm, wedge, adjoint, plus, scale
from split import subsets, lin, mm
from six import density, basis

pairs = [3<<(2*i) for i in range(12)]
directions = subsets(24,2)
phases = [(1,0),(0,1),(-1,0),(0,-1)]
def paired(j):
    return {sum(pairs[i] for i in I):phases[sum(I)%4]
            for I in combinations(range(12),j)}

def lift(A,down=False):
    B={}
    for (I,J),v in A.items():
        for i in range(24):
            if (i in I)!=down or (i in J)!=down:continue
            x,y=tuple(sorted(set(I)^{i})),tuple(sorted(set(J)^{i}))
            plus(B,(x,y),scale(v,(-1)**sum(j<i for j in I+J)))
    return B

def eye(j):
    return {(I,I):(1,0) for I in combinations(range(24),j)}

def diagonal(Y):
    N=norm(Y)
    R=[density(Y,i) for i in range(4)]
    a,p,q=[Q(norm(r),N*N) for r in R[1:]]
    v=a-Q(8,3)
    # Clear the denominators of each traceless component separately.
    assert v==0
    B=lin((69,R[2]),(-7*N,eye(2)))
    assert not lift(B,True)
    DB=lift(B)
    assert norm(DB)==20*norm(B)
    m=lcm(2024,230)
    E=lin((m,R[3]),(-56*(m//2024)*N,eye(3)),(-m//230,DB))
    assert not lift(E,True)
    assert q-Q(56**2,2024)-Q(9,5)*(p-Q(784,276))==Q(norm(E),(m*N)**2)
    F=Q(norm(wedge(Y,Y)),N*N)
    def term(g):
        return norm(wedge(adjoint(g,Y),Y))
    S=sum(term(basis(i)) for i in directions)
    # A complex unitary mix on 276 directions.
    S2=sum(term({i:(3,0),j:(0,4)})+term({i:(0,4),j:(3,0)})
           for i,j in zip(directions[::2],directions[1::2]))
    assert S2==25*S
    assert Q(S,N*N)==16-9*a+4*p-q+6*F and q>0
    print("444: F, variance, S, remainder",F,v,Q(S,N*N),Q(norm(E),(m*N)**2))
    return F,R[2]

def arithmetic():
    F=Q(comb(8,4)**2,comb(12,4))
    assert F==Q(980,99) and comb(16,8)==12870
    cap=Q(21,8)
    assert cap*(cap-Q(1,3))>6
    M=6*F-8-Q(56**2,comb(24,3))+Q(9*28**2,5*276)
    def f(x):
        return 3*F*x*x/(3*x+1)-Q(11,5)*x*x
    h=Q(1,13)
    slope=F*(1-(3*h+1)**(-2))-Q(22,5)*h
    T=lambda x:f(h)+(x-h)*slope
    # After clearing denominators, degree at most three: four exact values suffice.
    for x in (0,h,cap,3):
        assert (3*x+1)*(f(x)-T(x))==(x-h)**2*(3*F/(3*h+1)**2-Q(11,5)*(3*x+1))
    assert (f(cap)-T(cap))/(cap-h)**2==Q(841,93720)>0
    assert f(3)<T(3)
    gap=276*T(Q(28,276))-M
    assert gap==Q(99377,74360)>0 and f(3)+275*f(Q(1,11))==M
    print("tangent margin",gap,"; extending the tangent test to 3 fails")

def examples():
    Y=paired(4)
    F,R=diagonal(Y)
    assert F==Q(980,99) and norm(Y)==495
    I=eye(2)
    assert not mm(lin((1,R),(-1485,I)),lin((1,R),(-45,I)))
    assert mm(lin((1,R),(-1484,I)),lin((1,R),(-45,I)))
    assert norm(adjoint(paired(1),Y))==3*12*495
    # Three disjoint determinants also have one-orbital occupations 1/3.
    Z={255<<(8*i):phases[i] for i in range(3)}
    G,A=diagonal(Z)
    assert G==Q(4,3) and mm(A,A)==A and norm(A)==84
    print("paired spectrum and disjoint example passed; altered eigenvalue rejected")

if __name__=="__main__":
    arithmetic()
    examples()
