"""Exact exterior checks in Gaussian integers. Requires assertions."""
from math import comb as C, factorial as fact
from fractions import Fraction as Q
from random import Random
from itertools import combinations, product
from integer import wedge,adjoint,sgn,conj,inner,norm,plus,scale,mult
from split import subsets,lin,mm,star
from checkbalanced36 import trial
from six import basis

def contraction(X,n):
    out = {}
    for (i,j),z in X.items():
        for b in range(n):
            c = 1<<b
            if c&i&j:
                plus(out,(i^c,j^c),scale(z,sgn(c,i^c)*sgn(c,j^c)))
    return out

def lift(X,n):
    out = {}
    for (i,j),z in X.items():
        for b in range(n):
            c = 1<<b
            if not c&(i|j):
                plus(out,(i|c,j|c),scale(z,sgn(c,i)*sgn(c,j)))
    return out

def mat(V,op):
    return {(j,i):z for i in V for j,z in op(i).items()}

def eye(V):
    return {(j,j):(1,0) for j in V}

def trace(X):
    r,s = (sum(z[b] for (i,j),z in X.items() if i==j) for b in [0,1])
    assert s==0
    return r

def norming():
    n = 12
    full = (1<<n)-1
    def dual(X):
        return {full^i:scale(conj(z),sgn(i,full^i)) for i,z in X.items()}
    # Rotate orbitals 0 and 4 by a complex unitary with determinant one.
    X = {15:(3,0),30:(0,-4),240:(3,0),225:(0,4),3840:(5,0)}
    s = norm(X)
    assert s==75 and dual(wedge(X,X))==lin((10,X))
    V = [subsets(n,j) for j in range(4)]
    def R(j):
        T = mat(V[j],lambda i:adjoint(basis(i),X))
        return {ij:conj(z) for ij,z in mm(star(T),T).items()}
    def W(j):
        return mat(V[j],lambda i:wedge(basis(i),X))
    def M(j):
        return mat(V[j],lambda i:dual(wedge(adjoint(basis(i),X),X)))
    B,H = R(2),R(3)
    assert R(1)==lin((25,eye(V[1])))
    assert mm(star(W(2)),M(2))==lin((10,B))
    assert mm(star(W(3)),M(3))==lin((-10,H))
    assert lift(M(2),n)==lin((-2,M(3)),(5,W(3)))
    U = lift(B,n)
    assert mm(star(W(3)),W(3))==lin((1,U),(-1,H))
    # Use a Hermitian second-order multiplier with nonreal entries.
    z = Random(54)
    T = {(z.choice(V[2]),z.choice(V[2])):(1,2) for _ in range(11)}
    P = lin((1,T),(1,star(T)))
    E = lin((1,M(2)),(-10,mm(W(2),P)))
    G = lin((1,U),(-1,H))
    L = lift(P,n)
    assert mm(star(W(3)),lift(E,n)) == lin((20,U),(-15,G),(-10,mm(G,L)))
    # Primitive component, scaled by 8: C(H)=2B, C(B)=75 I.
    A = lin((8,H),(-2,U),(30,eye(V[3])))
    assert A and not contraction(A,n)
    assert inner(A,U)==(0,0)
    W3A = mm(W(3),A)
    low = contraction(contraction(contraction(W3A,n),n),n)
    w0 = Q(norm(low),36*C(8,3))
    ar = trace(mm(mm(A,A),H))
    assert w0*C(8,3)<=C(4,3)*ar
    assert norm(contraction(W3A,n))<=10*norm(W3A)+(18-10)*w0
    assert norm(contraction(W3A,n))<=10*trace(mm(mm(A,A),U))
    # Lift product / crossed contraction inequality.
    diff = lin((1,mm(U,L)),(-1,lift(mm(B,P),n)))
    z1 = contraction(mm(B,B),n)
    z2 = contraction(mm(P,P),n)
    assert 0<norm(diff)<=9*inner(z1,z2)[0]
    print("complex norming input",s,"primitive norm squared (scaled)",norm(A),
          "order zero",w0,"crossed norm squared",norm(diff))

def average(dim):
    # Orthogonal complex two-forms of common squared norm, with shared orbitals.
    n = 12
    V = [sum(1<<i for i in I) for I in combinations(range(8),2)]
    R = Random(dim+59)
    J = [3<<(2*i) for i in range(4)]
    R.shuffle(V)
    V = J+[x for x in V if x not in J]
    G = [{V[2*i]:(1,0),V[2*i+1]:(0,1)} for i in range(dim)]
    X = {i:(R.randrange(1,5),R.randrange(-4,4))
         for i in R.sample(subsets(n,8),17)}
    X[255] = (2,1)
    v = [[adjoint(basis(1<<l),g) for l in range(n)] for g in G]
    def rem(i,Z):
        return adjoint(G[i],Z)
    Z = {():X}
    for r in range(1,5):
        for I in product(range(dim),repeat=r):
            Z[I] = rem(I[0],Z[I[1:]])
    def T(r):
        return sum(norm(Y) for I,Y in Z.items() if len(I)==r)
    for r in range(1,4):
        B = E = D = 0
        for I in product(range(dim),repeat=r-1):
            Y = [Z[(i,)+I] for i in range(dim)]
            B += norm(lin(*[(1,wedge(g,y)) for g,y in zip(G,Y)]))
            for i,j in product(range(dim),repeat=2):
                for l in range(n):
                    w = adjoint(v[i][l],Y[j])
                    E += norm(w)
                    D += inner(w,adjoint(v[j][l],Y[i]))[0]
        assert B==2*T(r)+T(r+1)-D
        # Average by collecting monomials, integrating phases and the simplex.
        def integral(s,w):
            ans = 0
            for powers,y in w.items():
                q = fact(dim-1)
                for i in powers:q *= fact(i)
                ans += Q(q*norm(y),fact(s+dim-1))
            return ans
        def calc(l=None):
            w = {}
            for I in product(range(dim),repeat=r+1):
                z = tuple(I.count(i) for i in range(dim))
                y = Z[I] if l is None else adjoint(v[I[0]][l],Z[I[1:]])
                w[z] = lin((1,w.get(z,{})),(1,y))
            return integral(r+1,w)
        top = calc()
        avg = sum(calc(l) for l in range(n))
        assert top>0 and top*C(r+dim,r+1)==T(r+1)
        assert avg*fact(r+dim)==fact(r)*fact(dim-1)*(E+r*D)
        assert 2*top<=(n//2-4+r+1)*avg
        if dim>2:
            assert top*(E+r*D)!=(r+dim-1)*avg*T(r+1)
    print("sphere moments at three orders",dim,"directions")

if __name__=="__main__":
    trial(9)
    norming()
    for D in [2,3,4]:average(D)
