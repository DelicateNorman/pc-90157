"""Exact nonconstant pair weights, commutators, lift signs and projections."""
from fractions import Fraction as Q
from integer import inner,norm,wedge,adjoint,sgn,scale
from split import lin,subsets
from six import basis
from itertools import combinations

def test(p,g):
    n=3*p
    a=Q(1,3)
    x=a
    X={(2**p-1)<<(p*i):z for i,z in enumerate([(1,0),(0,1),(0,-1)])}
    L=lambda Y:wedge(g,Y)
    A=lambda Y:adjoint(g,Y)
    h=A(X)
    assert adjoint(h,X)==g and norm(g)==1
    def prod(Z,T):return inner(Z,T)[0]/Q(norm(X))
    def val(Y):return prod(Y,Y)
    gg={i:(s**3,0) for i,(s,t) in g.items()}
    gamma=inner(gg,g)[0]
    w=lin((1,gg),(-gamma,g))
    diag=[norm(adjoint(basis(1<<i),g)) for i in range(n)]
    def action(Z):
        return {j:scale(z,sum(d for i,d in enumerate(diag) if j>>i&1)) for j,z in Z.items()}
    D=lin((1,L(h)),(-x,X))
    J=lin((1,action(X)),(-2*a,X))
    def E(j):
        return lin((1,D),(j,J))
    wL=wedge(w,X);wA=adjoint(w,X)
    b=x+a
    assert val(L(X))==b
    for j in [2,3]:
        Y=Z=X
        for i in range(j-1):
            Y=A(Y)
            Z=L(Z)
        v=x-(j-1)*a-j*(j-1)*gamma
        u=x+j*a-j*(j-1)*gamma
        Ha,Hb=E(j-1),E(-j)
        Ga,Gb=wA,wL
        for i in range(j-1):
            Ha=A(Ha);Hb=L(Hb)
            if i:Ga=A(Ga);Gb=L(Gb)
        assert L(A(Y))==lin((v,Y),(1,Ha),(-j*(j-1),Ga))
        assert A(L(Z))==lin((u,Z),(1,Hb),(-j*(j-1),Gb))
    R=val(A(A(X)));B=val(L(L(X)))
    assert R==x*(x-a-2*gamma)+prod(D,E(1))
    assert B==b*(b+a-2*gamma)+prod(E(-1),E(-2))
    for op,y,q,z,c,r,s,o in [(A,R,x-2*a-6*gamma,wA,x-a-2*gamma,0,1,2),(L,B,x+3*a-6*gamma,wL,b+a-2*gamma,-1,-2,-3)]:
        zz=q*y+c*prod(E(r),E(o))+prod(op(E(s)),op(E(o)))-2*prod(z,op(E(o)))-6*prod(op(E(s)),z)+12*val(z)
        assert val(op(op(op(X))))==zz
        assert val(z)>0
    print(p,'gamma',gamma,'variances',val(D),val(J),'removal',R,val(A(A(A(X)))),'creation',B,val(L(L(L(X)))))
    return X
def uneven(p):
    return {3<<(2*i):(Q(r,7),0) for i,r in zip([0,1,2,p//2,p],[1,2,2,2,6])}
def lift_test(p):
    from math import comb as C
    g=uneven(p)
    X=test(p,g)
    n=3*p
    def dual(Y):
        from integer import conj
        full=(1<<n)-1
        return {full^j:scale(conj(z),sgn(j,full^j)) for j,z in Y.items()}
    def apply(j,y):
        return lin((Q((-1)**j,2),dual(wedge(adjoint(y,X),X))))
    def W(y):return wedge(y,X)
    assert dual(W(X))==lin((2,X))
    def Y2(y):return lin((1,apply(2,y)),(-Q(C(p,2),C(2*p,2)),W(y)))
    # Only list subsets of actual support of the input vector.
    def high(op,q,y):
        v=set()
        for i in y:
            for t in combinations([1<<l for l in range(n) if i>>l&1],q):
                v.add(sum(t))
        return lin(*[(1,wedge(basis(I),op(adjoint(basis(I),y)))) for I in v])
    def Y4(y):return lin((1,apply(4,y)),(-Q(C(p,4),C(2*p,4)),W(y)),(-Q(C(p-2,2),C(2*p-4,2)),high(Y2,2,y)))
    P=wedge(g,g)
    T=wedge(g,P)
    def G2(i):
        x,y=[1<<j for j in range(n) if i>>j&1]
        return wedge(adjoint(basis(x),g),adjoint(basis(y),g))
    V=[i for i in subsets(n,2) if G2(i)]
    def leg(i,d):
        return lin((g.get(i,(0,0))[0],g),(-d,G2(i)))
    for i in V:
        assert adjoint(basis(i),T)==lin((3,wedge(g,leg(i,2))))
    def rhs(op,d,order):
        return lin(*[(3,wedge(leg(i,d),op(wedge(g,basis(i))))) if order==4
                     else (3,wedge(wedge(g,leg(i,d)),op(basis(i)))) for i in V])
    for op,order in [(Y2,2),(Y4,4)]:
        value=high(op,6-order,T)
        assert value==rhs(op,2,order)
        assert value!=rhs(op,1,order)
    print('6th split identities pass',p)
def sixth_projection():
    from checkbalanced54 import lift,contraction,mat
    from math import comb as C, factorial
    n=18;p=6
    X={63:(1,0),4032:(0,1),258048:(0,-1)}
    def dual(Y):
        from integer import conj
        full=(1<<n)-1
        return {full^j:scale(conj(z),sgn(j,full^j)) for j,z in Y.items()}
    def M(j):return mat(subsets(n,j),lambda i:lin(((-1)**j,dual(wedge(adjoint(basis(i),X),X)))))
    def F(V,r):
        for _ in range(r):V=lift(V,n)
        return lin((Q(1,factorial(r)),V))
    prim={}
    for j in range(0,p+1):
        A=M(j)
        Cj=norm(A)
        Y=A
        for r,z in prim.items():
            coeff=Q(C(p-r,j-r),C(2*p-2*r,j-r))
            Y=lin((1,Y),(-coeff,F(z,j-r)))
            Cj-=coeff**2*C(2*p-2*r,j-r)*norm(z)
        assert not contraction(Y,n)
        if j%2:assert not Y
        else:
            assert norm(Y)==Cj>0
            prim[j]=Y
            print('degree',j,'square',Cj)
if __name__=="__main__":
    from checkbalanced36 import trial
    trial(12)
    lift_test(6)
    test(8,{3<<(2*i):(Q(v,11),0) for i,v in enumerate([1,2,4,6,8])})
    sixth_projection()
