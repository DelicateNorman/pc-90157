"""Exact exterior and matrix calculations in Gaussian integers. Run with assertions."""
from collections import defaultdict
from itertools import combinations
from math import comb
from random import Random
from integer import plus, mult, conj, scale, inner, norm, wedge, adjoint

def subsets(n, k):
    return [sum(1 << i for i in J) for J in combinations(range(n), k)]

def split_sign(I, J):
    return (-1)**sum(i > j for i in I for j in J)

def matrix(X, k):
    A = {}
    for mask, z in X.items():
        if z == (0, 0):
            continue
        S = [i for i in range(mask.bit_length()) if (mask >> i) & 1]
        for I in combinations(S, k):
            J = tuple(i for i in S if i not in I)
            A[I, J] = scale(z, split_sign(I, J))
    return A

def collapse(A):
    # Adjoint of the split map, not its inverse.
    Z = {}
    for (I, J), z in A.items():
        if set(I).isdisjoint(J):
            plus(Z, sum(1 << i for i in I+J), scale(z, split_sign(I, J)))
    return Z

def star(A, conjugate=True):
    return {(J, I): conj(z) if conjugate else z for (I, J), z in A.items()}

def mm(A, B):
    rows = defaultdict(list)
    for (I, J), z in B.items():
        rows[I].append((J, z))
    C = {}
    for (I, J), z in A.items():
        for L, w in rows[J]:
            plus(C, (I, L), mult(z, w))
    return C

def lin(*terms):
    D = {}
    for t, A in terms:
        for i, z in A.items():
            plus(D, i, scale(z, t))
    return D

def split_test(n):
    rng = Random(1711+n)
    X = {i: (rng.randrange(-4,5),rng.randrange(-4,5)) for i in subsets(n,4)}
    # Test (2) as equality of the representing vectors for every H, without
    # normalizing X: use the adjoint of actual wedge multiplication on the left.
    L = adjoint(X, wedge(X,X))
    A, K = matrix(X,1), matrix(X,2)
    def term(M, correct=True):
        return collapse(mm(mm(M,star(M,correct)),M))
    one, two = term(A), term(K)
    def rhs(c1=-2, c2=1, Z=two):
        return lin((2*norm(X),X),(c1,one),(c2,Z))
    assert L == rhs() and any(im for re, im in L.values())
    assert L != rhs(c1=2) and L != rhs(c2=2)
    assert L != rhs(Z=term(K,False))
    print(n, "orbitals:", comb(n,4), "complex columns passed; wrong sign, factor, transpose rejected")

def test_square():
    # Unnormalized real g with unequal and zero blocks, plus complex X with
    # non-pair coefficients. K g = s g. No stationarity is assumed.
    weights = (1,2,2,1,0,0,0)
    p = [3 << (2*i) for i in range(len(weights))]
    g = {u:(v,0) for u,v in zip(p,weights) if v}
    X = {p[i]|p[j]: (16 if (i,j)==(1,2) else 4,0)
         for i,j in combinations(range(4),2)}
    X.update({sum(1 << i for i in J): z for J,z in [
        ((0,2,4,6),(1,1)), ((1,3,5,7),(0,1)), ((0,2,8,12),(-1,1))]})
    s = 20
    assert adjoint(g,X) == lin((s,g))
    a, N, R = norm(g), norm(X), sum(v**4 for v in weights)
    G, A, K = matrix(g,1), matrix(X,1), matrix(X,2)
    H = wedge(g,g)
    GG, rho = mm(G,star(G)), mm(A,star(A))
    assert mm(matrix(H,1), star(A)) == lin((2*s,GG))
    def entry(i,j):
        return G.get(((i,),(j,)),(0,0))[0]
    D, outer = {}, {}
    P = list(combinations(range(2*len(weights)),2))
    for i,j in P:
        for k,l in P:
            ijkl = ((i,j),(k,l))
            plus(D, ijkl, (entry(i,k)*entry(j,l)-entry(i,l)*entry(j,k),0))
            plus(outer, ijkl, (entry(i,j)*entry(k,l),0))
    assert matrix(H,2) == lin((2,outer),(-2,D))
    assert inner(D,K) == (-2*s*a,0)
    t, imag = inner(GG,rho)
    assert imag == 0 and t*(a*a-R) >= 2*s*s*a*R
    KK = mm(K,star(K))
    T = inner(D,mm(KK,K))
    L = inner(wedge(X,H),wedge(X,X))
    assert L == (2*N*s*a - 4*s*t + 2*s**3*a - 2*T[0], -2*T[1])
    weighted = sum(weights[i//2]*weights[j//2]*KK.get(((i,j),(i,j)),(0,0))[0]
                   for i,j in P)
    assert 2*weighted < 3*t
    print("square test: K g = 20 g; t =",t,"weighted trace =",weighted,"cubic trace =",T)

def paired(m):
    # Derive row counts from actual signed entries, not the candidate degrees.
    pairs = [3 << (2*i) for i in range(m)]
    X = {i|j:(1,0) for i,j in combinations(pairs,2)}
    psi = wedge(X,X)
    assert norm(psi)*m*(m-1) == 6*(m-2)*(m-3)*norm(X)**2
    count = defaultdict(int)
    for (I,J), z in matrix(psi,4).items():
        d = 4-len(set(i//2 for i in I))
        assert d == 4-len(set(i//2 for i in J))
        assert z in [(-6,0),(6,0)] and (d != 2 or z == (6,0))
        count[I] += 1
    assert len(count) == comb(2*m,4) and sum(count.values()) == 70*comb(m,4)
    for I,c in count.items():
        d = 4-len(set(i//2 for i in I))
        assert c == comb(m-4+d,d)
    print("m =",m,":",len(count),"rows; degrees",sorted(set(count.values())))

if __name__ == "__main__":
    for n in (8,14):
        split_test(n)
    test_square()
    for m in (5,6,7,8,10,16):
        paired(m)
