"""Exact tests of the two-copy formula, independent of optimization."""
from fractions import Fraction as Q
from math import comb, factorial
from random import Random
from itertools import combinations
from integer import sgn, mult, norm, plus, scale, wedge, adjoint
from six import density, basis
from split import subsets, lin
from verify255 import harmonics

def transfer(V,forward=True,signs=True):
    W={}
    for (I,J),z in V.items():
        if not forward:
            I,J=J,I
        m=J & ~I
        while m:
            bit=m&-m
            m^=bit
            r=sgn(bit,I)*sgn(bit,J^bit) if signs else 1
            k=(I|bit,J^bit) if forward else (J^bit,I|bit)
            plus(W,k,scale(z,r))
    return W

def moments(Y,b,project=False):
    N=norm(Y)
    p=[norm(density(Y,j)) for j in range(6)]
    p+=p[-2::-1]
    W={(i,j):mult(a,c) for i,a in Y.items() for j,c in Y.items()}
    V=W
    table=[]
    for l in range(11):
        if l:V=transfer(V)
        r=10-l
        expected=sum((-1)**j*comb(10-j,r)*v for j,v in enumerate(p))
        assert norm(V)==factorial(l)**2*expected
        table.append(expected)
    assert table[10]==norm(wedge(Y,Y))
    assert table[8]==sum(norm(wedge(Y,adjoint(basis(I),Y))) for I in subsets(24,2))
    proj=sum(u*z for u,z in zip(table,b))
    assert 0<=proj<=N*N
    if project:
        # E*E on the equal-degree sector has eigenvalues k(k+1).
        # Form the spectral projector by multiplying its ten other factors.
        V=W
        scale2=1
        for k in range(11):
            if k==2:continue
            d=k*(k+1)
            V=lin((1,transfer(transfer(V),False)),(-d,V))
            scale2*=6-d
        assert norm(V)==proj*scale2**2 and proj>0
        assert transfer(transfer(V),False)==lin((6,V))
        assert norm(transfer(W,signs=False))!=norm(transfer(W))
    print("number of strings checked",len(table),"F, S2, mass at k=2:",
          Q(table[10],N*N),Q(table[8],N*N),proj/(N*N))

def tests():
    _,b=harmonics()
    rng=Random(255)
    # Six fixed orbitals leave a small nontrivial space for a direct projector.
    A={63 | (i<<6):(rng.randint(-3,3),rng.randint(-3,3))
       for i in rng.sample(subsets(9,4),24)}
    moments(A,b,True)
    # Include disjoint ten-subsets, so the tenth transfer is nonzero.
    Y={sum(1<<i for i in rng.sample(range(24),10)):
       (rng.randrange(1,5),rng.randrange(-3,4)) for _ in range(12)}
    Y[1023]=(1,2)
    Y[1023<<10]=(-1,1)
    assert norm(wedge(Y,Y))>0
    moments(Y,b)
    def P(j):
        return {sum(3<<(2*i) for i in I):(1,0) for I in combinations(range(12),j)}
    X,Y=P(2),P(5)
    F=Q(147,22)
    assert norm(wedge(X,Y))==F*norm(X)*norm(Y)
    assert norm(wedge(Y,Y))==F*norm(Y)**2
    g=P(1)
    assert norm(adjoint(g,Y))==Q(10,3)*norm(g)*norm(Y)
    assert norm(wedge(g,Y))==Q(7,2)*norm(g)*norm(Y)
    print("paired trial, contracted and extended two-form constants verified")

if __name__=="__main__":
    tests()
