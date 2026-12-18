"""Exact operator tests with complex integer coefficients. No dense large tensors."""
from fractions import Fraction as Q
from math import comb as C
from integer import adjoint, wedge, norm, inner, plus, mult, scale
from six import basis, density
from checkbalanced36 import trial

phase = [(1,0),(0,1),(-1,0),(0,-1)]
def combine(*terms):
    out = {}
    for z,X in terms:
        for i,w in X.items():
            plus(out,i,mult(z,w))
    return out

def modes(n):
    # Nonproportional, orthogonal two-forms with overlapping orbital supports.
    p = [3<<(2*i) for i in range(n//2)]
    g = {x:phase[i%4] for i,x in enumerate(p)}
    h = {x:mult(g[x],phase[(1+2*i)%4]) for i,x in enumerate(p[:4])}
    for i in range(4,len(p)):
        h[(1<<(2*i))+(1<<(2*(4+(i-3)%(len(p)-4))+1))] = phase[(3*i)%4]
    assert norm(g)==norm(h) and inner(g,h)==(0,0)
    return g,h

def deriv(G,n):
    return [[adjoint(basis(1<<i),g) for i in range(n)] for g in G]

def recur(X,G,r):
    Z = [[X]]
    for s in range(1,r+1):
        Z.append([adjoint(G[0],z) for z in Z[-1]]+[adjoint(G[1],Z[-1][-1])])
    return Z

def total(Y):
    return sum(C(len(Y)-1,i)*norm(x) for i,x in enumerate(Y))

def test(X,n,depth):
    G = modes(n)
    v = deriv(G,n)
    Z = recur(X,G,depth+1)
    W = norm(G[0])
    changed = 0
    for r in range(1,depth+1):
        A = B = E = D = Et = 0
        for j in range(r):
            w = C(r-1,j)
            L,R = Z[r][j:j+2]
            vec = combine(((1,0),wedge(G[0],L)),((1,0),wedge(G[1],R)))
            B += w*norm(vec)
            for i in range(n):
                a,b,c,d = [adjoint(v[h][i],Y) for h,Y in
                           [(0,L),(1,L),(0,R),(1,R)]]
                A += w*(norm(a)+norm(d))
                D += w*(norm(a)+norm(d)+2*inner(b,c)[0])
                E += w*(norm(a)+norm(b)+norm(c)+norm(d))
        for j in range(r+2):
            for i in range(n):
                Y = {}
                if j<=r:
                    Y = combine(((C(r,j),0),adjoint(v[0][i],Z[r][j])))
                if j>=1:
                    Y = combine(((1,0),Y),
                                ((C(r,j-1),0),adjoint(v[1][i],Z[r][j-1])))
                Et += Q(r+1,C(r+1,j))*norm(Y)
        direct = sum(total(recur(adjoint(y,X),G,r)[r]) for u in v for y in u)
        assert direct==E and Et==E+r*D
        assert total(Z[r])**2<=B*total(Z[r-1])
        assert B==W*total(Z[r])+total(Z[r+1])-D
        if A!=D:
            changed += 1
            assert B!=W*total(Z[r])+total(Z[r+1])-(2*A-D)
        d = next(iter(X)).bit_count()
        assert (n//2-(d+1)//2+r+1)*Et>=2*(r+1)*total(Z[r+1])
    assert changed
    print(n,d,"orders",depth,"wrong cross signs rejected",changed)
def eigen_test(m,k):
    # Paired powers on the chosen active pairs, all phases nontrivial.
    from itertools import combinations
    def state(k):
        return {sum(3<<(2*i) for i in I):phase[sum(I)%4]
                for I in combinations(range(m),k)}
    X = state(k)
    M = norm(X)
    g = state(1)
    A = adjoint(g,X)
    assert adjoint(A,X)==combine(((C(m-1,k-1)*(m-k+1),0),g))
    u = Q(norm(A),M*m)
    assert u==Q(k*(m-k+1),m)
    for i in range(m):
        P = 3<<(2*i)
        v = {j:x for j,x in g.items() if j!=P}
        Z = adjoint(basis(P),X)
        Y = {j:x for j,x in X.items() if not (j&P)}
        W = {j:x for j,x in A.items() if not (j&P)}
        assert M==3*norm(Z) and norm(Y)*3==2*M
        # Top-direction equation and the empty/occupied components.
        assert inner(Y,wedge(v,Z))==scale(g[P],u*M-norm(Z))
        if g[P][1]: assert inner(wedge(v,Z),Y)!=scale(g[P],u*M-norm(Z))
        assert W==combine(((1,0),adjoint(v,Y)),((g[P][0],-g[P][1]),Z))
        assert adjoint(basis(P),A)==adjoint(v,Z)
        assert Q(1,m)<=(u+Q(1,3))/(Q(9,2)*u*u-u+Q(1,2))
        assert norm(wedge(v,Z))<=norm(adjoint(v,Z))+(m-1)*norm(Z)
    print(m,k,"eigenvector projections and one-pair bound")
if __name__=="__main__":
    eigen_test(6,2)
    eigen_test(9,3)
    for k in (7,8):
        trial(k)
        n,d = 6*k,2*k
        X = {((1<<d)-1)<<(j*d):phase[j] for j in range(3)}
        assert density(X,1)=={((i,),(i,)):(1,0) for i in range(n)}
        test(X,n,3)
        test(adjoint(basis(1<<3),X),n,3)
    # Check the last step on a smaller, non-uniform state.
    X = {((1<<8)-1)<<i:phase[i%4] for i in range(7)}
    test(X,16,4)
    test(adjoint(basis(2),X),16,3)
