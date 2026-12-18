"""Independent Gaussian integer and rational checks for balanced60.md."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb as C
from integer import adjoint, wedge, plus, inner, norm, scale, mult, conj, sgn
from split import lin, mm, star, subsets
from six import basis
from checkbalanced54 import contraction, lift, mat
from checkbalanced36 import trial

def apply(A,Y):
    return {i:z for (i,j),z in mm(A,{(i,0):z for i,z in Y.items()}).items()}

def test(X,lamb):
    p=4
    n=12
    s=norm(X)
    def dual(H):
        return {4095^i:scale(conj(z),sgn(i,4095^i)) for i,z in H.items()}
    assert dual(wedge(X,X))==lin((lamb,X))
    W2=mat(subsets(n,2),lambda i:wedge(basis(i),X))
    W4=mat(subsets(n,4),lambda i:wedge(basis(i),X))
    M2=mat(subsets(n,2),lambda i:dual(wedge(adjoint(basis(i),X),X)))
    M4=mat(subsets(n,4),lambda i:dual(wedge(adjoint(basis(i),X),X)))
    assert contraction(contraction(M4,n),n)==lin((2,M2))
    tau=Q(C(p-2,2),C(2*p-4,2))
    sigma=Q(1,70)-6*tau*Q(6,28)
    Y4=lin((1,M4),(-tau/2,lift(lift(M2,n),n)),(-lamb*sigma,W4))
    assert not contraction(Y4,n)
    assert contraction(lin((1,Y4),(2*lamb*sigma,W4)),n)
    Z0=norm(wedge(X,X))
    Z2=norm(M2)-Q(C(4,2)**2,C(8,2))*Z0
    Z4=norm(M4)-Q(1,70)*Z0-Q(1,6)*Z2
    assert norm(Y4)==Z4>0
    print("Z4, unnormalized",Z4)
    return M2,W2,Y4

def unequal():
    X={15:(1,0),240:(0,1),3840:(0,-1)}
    M,W,Y=test(X,2)
    g={3:(Q(3,5),0),48:(Q(4,5),0)}
    P=wedge(g,g)
    h=adjoint(g,X)
    assert adjoint(h,X)==g
    x=Q(norm(h),norm(X))
    b=x+Q(1,3)
    assert norm(wedge(g,X))==b*norm(X)
    gg={i:(u**3,0) for i,(u,_) in g.items()}
    tau=inner(g,gg)[0]
    w=lin((1,gg),(-tau,g))
    assert inner(g,w)==(0,0) and norm(w)>0
    assert norm(P)==2*(1-tau)
    # The one-particle matrix of g is diagonal in the chosen basis.
    diag=[norm(adjoint(basis(1<<i),g)) for i in range(12)]
    def occupation(Z):
        out={}
        for i,d in enumerate(diag):
            for j,z in Z.items():
                if j>>i&1:plus(out,j,scale(z,d))
        return out
    assert adjoint(g,occupation(X))==lin((1,occupation(h)),(2,adjoint(gg,X)))
    D=lin((1,wedge(g,h)),(-x,X))
    A=lin((1,occupation(X)),(Q(-2,3),X))
    R=norm(adjoint(g,h))/norm(X)
    assert R==x*(x-Q(1,3)-2*tau)+(norm(D)+inner(D,A)[0])/norm(X)
    assert norm(A)/norm(X)<=2*(4*max(diag)-Q(2,3))**2
    V=subsets(12,2)
    def col(i):
        a,b=[j for j in range(12) if i>>j&1]
        return wedge(adjoint(basis(1<<a),g),adjoint(basis(1<<b),g))
    T=mat(V,col)
    assert apply(T,g)==gg and star(T)==T
    for i in V:
        assert adjoint(basis(i),P)==lin((2*g.get(i,(0,0))[0],g),(-2,col(i)))
    # M here is twice the map in units in which W is unchanged.
    proj=mat(V,lambda i:lin((g.get(i,(0,0))[0],g)))
    c=(6-x)/(28-b)
    E=lin((Q(1,2),M),(-c,W),(c-x/b,mm(W,proj)))
    assert inner(apply(E,g),wedge(g,X))==(0,0)
    assert norm(E)/norm(X)==Q(norm(M),4*norm(X))-x*x/b-(6-x)**2/(28-b)
    L=lambda K:lin((Q(1,2),apply(lift(lift(K,12),12),P)))
    R1=wedge(lin((1,g),(-1,gg)),apply(E,g))
    R2=lin(*[(1,wedge(col(i),apply(E,
             lin((1,basis(i)),(-g.get(i,(0,0))[0],g))))) for i in V])
    assert L(E)==lin((2,R1),(-2,R2))
    assert L(E)!=lin((2,R1),(2,R2))
    assert L(mm(W,proj))==lin((2,wedge(lin((1,g),(-1,gg)),wedge(g,X))))
    print("nonconstant weights: variance, split, projected error and signs verified")

if __name__=="__main__":
    trial(10)
    test({15:(3,0),30:(0,-4),240:(3,0),225:(0,4),3840:(5,0)},10)
    unequal()
