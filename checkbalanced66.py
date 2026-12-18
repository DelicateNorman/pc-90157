"""Small exact exterior checks. These examples do not replace the proof."""
from math import comb as C, factorial
from random import Random
from fractions import Fraction as Q
from integer import norm, wedge, adjoint, inner, sgn, plus, scale, mult
from split import subsets, lin, mm, star, matrix
from six import basis
from checkbalanced36 import trial
from checkbalanced54 import contraction, lift, mat, trace

def example(n,p):
    gen=Random(66+p)
    def sample(r):
        return {i:(gen.randrange(-3,4),gen.randrange(1,4)) for i in
                gen.sample(subsets(n,r),19)}
    X,Y=sample(p),sample(p+1)
    U=[subsets(n,i) for i in range(4)]
    def reds(Z,r):
        M=matrix(Z,r)
        return mm(M,star(M))
    def terms(r):
        return trace(mm(reds(X,r),reds(Y,r)))
    q=list(map(terms,range(p+1)))
    # Transfer one orbital at a time on the actual tensor.
    Z={(i,j):mult(v,w) for i,v in X.items() for j,w in Y.items()}
    weights=[]
    for r in range(p+1):
        z=Q(norm(Z),factorial(r)**2)
        assert z==sum((-1)**i*C(p-i,r-i)*q[i] for i in range(r+1))
        weights.append(z)
        W={}
        for (i,j),v in Z.items():
            k=i&~j
            while k:
                b=k&-k
                plus(W,(i^b,j|b),scale(v,sgn(b,i^b)*sgn(b,j)))
                k^=b
        Z=W
    lam=[]
    for r in range(p,-1,-1):
        v=weights[r]-sum(C(p-j,r)*C(p+1-j+r,r)*w for j,w in enumerate(lam))
        assert v>=0
        lam.append(v/C(2*r+1,r))
    assert sum(lam)==norm(X)*norm(Y)
    for r in range(p+1):
        assert q[r]==sum(w*sum((-1)**l*C(p-j,l)*C(p+1-j,l)*C(j,r-l)
                               for l in range(r+1)) for j,w in enumerate(lam))

    # Cross contraction as a matrix of inner products.
    h={i:adjoint(basis(i),X) for i in U[2]}
    V={(k,i):inner(wedge(basis(k),z),Y) for i,z in h.items() for k in U[3]}
    assert norm(V)==q[p-2]>0
    assert q[p-2]!=q[p-1]
    # Produce a primitive Hermitian matrix with some overlapping row and
    # column indices. Disjoint entries alone would not test cancellation.
    P={(gen.choice(U[3]),gen.choice(U[3])):(2,3) for _ in range(8)}
    P=lin((1,P),(1,star(P)))
    A=D=P
    coef=Q(1)
    for r in range(1,4):
        D=contraction(D,n)
        coef=-coef/(r*(n-5+r))
        E=D
        for _ in range(r):E=lift(E,n)
        A=lin((1,A),(coef,E))
    assert A and star(A)==A and not contraction(A,n)
    assert contraction(P,n) and any(i&j and v[1] for (i,j),v in A.items())
    def compare(A):
        T=mat(U[3],lambda i:wedge(basis(i),X))
        lhs=contraction(contraction(mm(T,A),n),n)
        out={}
        cost=0
        for j in U[1]:
            for i in U[2]:
                if i&j:continue
                g={k:scale(A[k,i|j],sgn(i,j)) for k in U[3] if (k,i|j) in A}
                cost+=norm(g)
                for k,v in wedge(g,h[i]).items():plus(out,(k,j),v)
        assert cost==3*norm(A)
        assert norm(out)>0
        return lhs==lin((2,out))
    assert compare(A) and not compare(P)
    print("degrees",p,p+1,"mixed trace",q[p-2],
          "all transfers; divided contraction and nonprimitive control passed")

if __name__=="__main__":
    trial(11)
    example(9,4)
    example(10,6)
