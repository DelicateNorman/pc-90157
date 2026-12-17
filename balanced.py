"""Exact checks for balanced.md with determinant signs and Gaussian integers."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb
from integer import adjoint, norm, wedge, plus, scale, inner, mult
from split import lin, subsets, mm, star
from six import density, basis

def unit(k):
    return {(I,I):(1,0) for I in combinations(range(18),k)}

def lift(A, down):
    result = {}
    for (I,J),z in A.items():
        S,T = set(I),set(J)
        for i in (S & T if down else set(range(18))-S-T):
            U,V = tuple(sorted(S^{i})),tuple(sorted(T^{i}))
            a = sum(k<i for k in I)+sum(k<i for k in J)
            plus(result,(U,V),scale(z,(-1)**a))
    return result

def check(label,X):
    N = norm(X)
    R = [density(X,j) for j in range(4)]
    assert lin((3,R[1])) == lin((N,unit(1)))
    for j in range(1,4):
        assert lift(R[j],True)==lin((7-j,R[j-1]))
    A = lin((153,R[2]),(-15*N,unit(2)))
    assert not lift(A,True)
    D = lift(A,False)
    assert norm(D)==14*norm(A) and lift(D,True)==lin((14,A))
    assert lift(D,True)!=lin((13,A))
    p,q = [Q(norm(r),N**2) for r in R[2:]]
    F = Q(norm(wedge(X,X)),N**2)
    assert F==-2+2*p-q and F<=(18*p-17)/21
    # The sum below is on standard determinant vectors, not an eigenbasis.
    total = 0
    traces = [{} for j in range(4)]
    for mask in subsets(18,2):
        h = adjoint(basis(mask),X)
        total += norm(wedge(h,X))
        for j in range(4):
            for ij,z in density(h,j).items():
                plus(traces[j],ij,z)
    for j in range(4):
        assert traces[j]==lin((comb(6-j,2),R[j]))
    assert Q(total,N**2)==1+p+3*F
    print(label,"F,p,q",F,p,q,"sum",Q(total,N**2),"contraction slack",(18*p-17)/21-F)
    return F,p,R[2]

def run():
    # Pair phases have unit modulus. Nonflat phases on triples in the
    # second sample keep uniform orbital occupations but change correlations.
    pairs = [3<<(2*i) for i in range(9)]
    phases = [(1,0),(0,1),(-1,0),(0,-1)]
    def state(fn):
        return {sum(pairs[i] for i in S):phases[fn(*S)%4]
                for S in combinations(range(9),3)}
    X = state(lambda i,j,k:i+j+k)
    F,p,M = check("paired",X)
    assert (F,p)==(Q(100,21),Q(13,2))
    N = norm(X)
    assert N==84
    I = unit(2)
    # Eigenvalues of the unnormalized split product: 196 and 7.
    assert not mm(lin((1,M),(-196,I)),lin((1,M),(-7,I)))
    assert mm(lin((1,M),(-195,I)),lin((1,M),(-7,I)))
    assert sum(z[0] for (A,B),z in M.items() if A==B)==196+152*7
    # Check equality in (5) individually on a spanning set of eigenvectors.
    g = {p:phases[i%4] for i,p in enumerate(pairs)}
    count = 0
    for i in [None]+subsets(18,2):
        if i is None:
            v = g
        else:
            v = lin((9,basis(i)),(-1,{j:mult(z,inner(g,basis(i))) for j,z in g.items()}))
        h = adjoint(v,X)
        assert norm(h)==(196 if i is None else 7)*norm(v)
        assert F*norm(h)**2*N == norm(wedge(v,X))*norm(wedge(h,X))
        count += 1
    print("paired eigenvalue polynomial and",count,"direction tests passed; altered eigenvalue rejected")
    Y = state(lambda i,j,k:i*j+j*k+k*i)
    assert check("nonfactor phases",Y)[0] < F
    Z = {sum(pairs[i] for i in range(j,j+3)):phases[j%4] for j in (0,3,6)}
    assert check("three disjoint determinants",Z)[0] < F

if __name__=="__main__":
    run()
