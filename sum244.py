"""Checks of the two bases and the residual sum for degrees (4,8,8)."""
from fractions import Fraction as Q
from itertools import combinations
from random import Random
from integer import norm, adjoint, wedge, mult
from split import subsets
from six import basis, density

pairs=[3<<(2*i) for i in range(10)]
def sumtest(Y):
    n=norm(Y)
    R=[density(Y,j) for j in range(5)]
    a,p,q,r=[Q(norm(D),n*n) for D in R[1:]]
    v=a-Q(16,5)
    F=Q(norm(wedge(Y,Y)),n*n)
    assert F==2-2*a+2*p-2*q+r
    def term(g):
        return norm(wedge(adjoint(g,Y),Y))
    indices=subsets(20,2)
    S=Q(sum(term(basis(i)) for i in indices),n*n)
    # A unitary mixing with genuinely imaginary off-diagonal entries.
    S2=Q(sum(term({i:(3,0),j:(0,4)})+term({i:(0,4),j:(3,0)})
             for i,j in zip(indices[::2],indices[1::2])),25*n*n)
    assert S2==S==16-9*a+4*p-q+6*F
    assert S!=28-21*a+16*p-12*q+6*r
    assert q>=Q(56**2,1140)+Q(441,153)*v+Q(9,4)*(p-Q(784,190)-Q(49,18)*v)
    assert S<=6*F-Q(94,15)+Q(7,4)*p
    print("F, variance, two-particle purity, S:",F,v,p,S)
    return F

def main():
    rng=Random(244)
    A={i:(rng.randrange(-3,4),rng.randrange(-3,4))
       for i in rng.sample(subsets(20,8),97)}
    assert sumtest(A)<5
    X,Y=[{sum(S):(1,0) for S in combinations(pairs,j)} for j in (2,4)]
    F=sumtest(Y)
    N,M=norm(X),norm(Y)
    assert F==5==Q(norm(wedge(X,Y)),N*M)
    for g in [{i:(1,0) for i in pairs}]+[basis(i) for i in subsets(20,2)]:
        k=wedge(g,X)
        h=adjoint(g,Y)
        assert norm(wedge(k,Y))==F*N*norm(h)
        full=(1<<20)-1
        val=wedge(k,wedge(h,Y))[full]
        # X is unnormalized and h already includes one factor sqrt(M).
        assert mult(val,val)==(F*N*norm(h)**2,0)
        assert mult(val,val)!=(F*N*norm(h)**2*M,0)
    print("190 columns plus the sum of pairs; transfer checks passed")


def arithmetic():
    from scalar import coef
    from itertools import pairwise
    from math import comb
    x=lambda r:r*r/5
    A=lambda r:1+x(r)
    T=lambda r:7*A(r)/4-3*r/2
    small=Q(21,11)
    for l,b in pairwise([Q(0),Q(21,22),Q(105,88),Q(63,44),small]):
        assert min(coef(lambda u: Q(2,15)-x(u)*T(u),4,l,b))>0
    assert min(coef(lambda u: Q(3,16)-x(u)*T(u)*(A(u)-T(u)),6,Q(1),small))>0
    assert min(coef(lambda u: Q(9,50)-x(u)*T(u)*(A(u)-T(u)),6,Q(1),small))<0
    H=1+Q(7,9)*x(small)
    C=(30-Q(94,15))/(5-Q(7,4)*H)
    assert C==Q(21538,2049)
    assert Q(49,9)**2-Q(45,16)*C==Q(34729,442584)
    for a,b in [(2,4),(4,4)]:
        assert Q(comb(a+b,a)*comb(10-b,a),comb(10,a))==5
        print("cut",2*a,2*(a+b),"trace",comb(2*(a+b),2*a))
    print("five positive-coefficient tests passed; false 9/50 variant rejected")

if __name__=="__main__":
    arithmetic()
    main()
