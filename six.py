"""Independent finite diagnostics for six.md on 16 orbitals; exact arithmetic."""
from fractions import Fraction as Q
from itertools import combinations
from random import Random
from integer import wedge, adjoint, norm, inner, mult
from split import subsets, lin, mm, star, matrix

def density(A,j):
    S = matrix(A,j)
    return mm(S,star(S))

def basis(i):
    return {i:(1,0)}

def check(X,Y):
    N, M = norm(X), norm(Y)
    T = []
    for j in range(5):
        re, im = inner(density(X,j), density(Y,j))
        assert im == 0 and re > 0
        T.append(re)
    B = adjoint(X,Y)
    xy = norm(wedge(X,Y))
    assert T[4] == norm(B) and xy == T[0]-T[1]+T[2]-T[3]+T[4]
    assert xy != T[0]-T[1]+T[2]+T[3]+T[4]
    v = [adjoint(adjoint(basis(i),X),Y) for i in subsets(16,1)]
    con = lin(*[(1,adjoint(basis(1<<i),v[i])) for i in range(16)])
    assert con == lin((-4,B)) and con != lin((4,B))
    assert sum(map(norm,v)) == T[3] and 16*T[4] <= 14*T[3]
    gs = [adjoint(basis(i),X) for i in subsets(16,2)]
    assert sum(norm(adjoint(g,Y)) for g in gs) == T[2]
    assert sum(norm(g) for g in gs) == 6*N
    assert lin(*[(1,density(g,1)) for g in gs]) == lin((3,density(X,1)))
    assert sum(norm(wedge(g,X)) for g in gs) == 6*N*N-3*norm(density(X,1))+norm(density(X,2))
    assert sum(sum(u*u for u in inner(wedge(g,X),Y)) for g in gs) == norm(adjoint(B,X))
    print("mixed traces",T,"squared product",xy)
    return Q(xy,N*M)

def phase(Y,k):
    # Coefficient of t^2 after four rotations of t; interpolate at 0,1,2
    # (odd powers and z^2/conjugate(z)^2 terms cancel).
    def averages(t):
        n = w = 0
        for z in [(t,0),(-t,0),(0,t),(0,-t)]:
            W = lin((1,Y),(1,{i:mult(z,c) for i,c in k.items()}))
            n += norm(W)**2
            w += norm(wedge(W,W))
        return n,w
    a,b,c = averages(0),averages(1),averages(2)
    v,w = [Q(16*j-l-15*i,48) for i,j,l in zip(a,b,c)]
    assert v == 2*(norm(Y)*norm(k)+sum(i*i for i in inner(Y,k)))
    assert w == 4*norm(wedge(Y,k)) and w != 2*norm(wedge(Y,k))
    return v,w

def random_test():
    rng = Random(233)
    def sample(k,n):
        return {i:(rng.randrange(-3,4),rng.randrange(-3,4)) for i in rng.sample(subsets(16,k),n)}
    X,Y = sample(4,95),sample(6,161)
    check(X,Y)
    k = lin((1,sample(6,73)),(1,{i:mult((0,1),s) for i,s in Y.items()}))
    assert inner(Y,k)[1]
    phase(Y,k)
    assert adjoint(X,Y,True) != adjoint(X,Y)
    print("complex phase interpolation and mixed checks passed; wrong factors, signs and adjoint rejected")

def paired_test():
    from integer import sgn
    from collections import Counter
    pairs = [3<<(2*i) for i in range(8)]
    def P(k):
        return {sum(a):(1,0) for a in combinations(pairs,k)}
    X,Y = P(2),P(3)
    F = check(X,Y)
    assert F == Q(25,7) == Q(norm(wedge(Y,Y)),norm(Y)**2)
    assert Q(norm(wedge(X,X)),norm(X)**2) == Q(45,14)
    assert 1+Q(45,28)+Q(7,18)*Q(16,9) == Q(7481,2268) < F
    for g in [basis(i) for i in subsets(16,2)] + [P(1)]:
        k = wedge(g,X)
        assert norm(wedge(Y,k)) == 100*norm(adjoint(g,Y))
        assert 2*norm(wedge(Y,k)) <= F*(56*norm(k)+sum(i*i for i in inner(Y,k)))
    v,w = phase(Y,Y)
    assert w == v*F
    print("paired F =",F,"120 transfer columns plus the sum of pairs; longitudinal phase equality")

    full = (1<<16)-1
    def doubles(i):
        return sum(i&p == p for p in pairs)
    top, counts = {}, Counter()
    for i in subsets(16,6):
        row = {}
        for x in X:
            if not i&x:
                j = full^(i|x)
                row[j] = sgn(x,i)*sgn(x|i,j)
                assert doubles(j)==doubles(i)
        d = doubles(i)
        assert len(row)==[1,3,6,10][d]
        counts[len(row)] += 1
        if d==3:
            assert set(row.values())=={1}
            top[i] = set(row)
    assert len(top)==56
    # Explore the actual two-step graph; it is NOT complete.
    start = next(iter(top))
    reached = set([start])
    while True:
        more = {l for i in reached for j in top[i] for l in top[j]}-reached
        if not more:
            break
        reached.update(more)
    assert reached==set(top)
    assert any(top[start].isdisjoint(top[i]) for i in top)
    print("8008 row degrees",sorted(counts.items()),"square connected but not positive everywhere")

if __name__=="__main__":
    random_test()
    paired_test()
