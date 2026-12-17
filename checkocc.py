"""Independent determinant checks of the variation and physical estimate."""
from fractions import Fraction as Q
from random import Random
from integer import norm, inner, wedge, mult, adjoint
from split import lin, matrix, mm
from six import density

def constants(m):
    return Q(6*(m-2)*(m-3),m*(m-1)), Q(3*m-14,2*m-2)

def score(X,k):
    return norm(wedge(X,X))+k*norm(density(X,1))

def derivative(m):
    rng=Random(564+m)
    F,k=constants(m)
    def example():
        return {sum(1<<i for i in rng.sample(range(2*m),4)):
                (rng.randrange(-4,5),rng.randrange(-4,5)) for _ in range(39)}
    X=example()
    Y=lin((1,example()),(1,{i:mult(v,(1,-2)) for i,v in X.items()}))
    assert score(X,k)<(F+8*k/m)*norm(X)**2
    assert inner(X,Y)[1] and norm(wedge(X,X))>0
    for phase in [(1,0),(0,1)]:
        H={i:mult(v,phase) for i,v in Y.items()}
        def d(s):return score(lin((1,X),(s,H)),k)-score(lin((1,X),(-s,H)),k)
        slope=(8*d(1)-d(2))/12
        T=[inner(matrix(H,i),mm(density(X,i),matrix(X,i)))[0] for i in range(3)]
        P=inner(wedge(H,X),wedge(X,X))[0]
        assert P==2*T[0]-2*T[1]+T[2]
        assert slope==4*(P+k*T[1]) and T[1] and slope!=4*(P+2*k*T[1])
    print(m,"complex variation in both directions; doubled purity weight rejected")

def pair(m):
    g={3<<(2*i):[(1,0),(0,1),(-1,0),(0,-1)][i%4] for i in range(m)}
    return {i:(a//2,b//2) for i,(a,b) in wedge(g,g).items()}
def variance(A,m):
    d=next(iter(A)).bit_count()
    return Q(norm(density(A,1)),norm(A)**2)-Q(d*d,2*m)

def endpoint(m):
    F,k=constants(m)
    X=pair(m)
    assert score(X,k)==(F+8*k/m)*norm(X)**2
    assert variance(X,m)==0
    D={15:(1,0)}
    assert F>k*variance(D,m)
    assert F<(Q(3*(m-3),2*(m-1))+Q(1,10**6))*variance(D,m)
    print(m,"F, k, determinant margin",F,k,F-k*variance(D,m))

def physical(m):
    # An active paired block and an orthogonal determinant on eight new orbitals.
    F,k=constants(m)
    X=pair(m-4)
    W=wedge(X,X)
    Y=lin((1,W),(1,{255<<(2*m-8):(0,8)}))
    C=adjoint(X,Y)
    assert C==lin((Q(norm(W),norm(X)),X)) and C!=adjoint(X,Y,True)
    lam=Q(norm(C),norm(X)*norm(Y))
    # The second block has squared norm 64 before normalization.
    assert lam>Q(64,norm(Y)) and lam==Q(norm(W)**2,norm(Y)*norm(X)**2)
    assert norm(matrix(Y,4))==70*norm(Y)
    U=lin((Q(1,norm(Y)),density(Y,1)),(Q(-2,norm(X)),density(X,1)))
    delta=Q(norm(W),norm(X)**2)-lam
    assert 0<lam*norm(U)<=4*delta
    assert k*variance(X,m)+delta<=F-lam
    assert 0<variance(Y,m)<=(4/k+4/lam)*(F-lam)
    print(m,"squared split norm, one-body spread, residual",lam,variance(Y,m),delta)

if __name__=="__main__":
    for m in (12,13,18):
        derivative(m)
        endpoint(m)
    physical(12)
