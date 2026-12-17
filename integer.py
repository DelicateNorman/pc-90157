"""Exact determinants and Gaussian-integer forms. No floating-point operations."""
from itertools import combinations
from math import comb

def indices(k):
    return [sum(1<<i for i in I) for I in combinations(range(12),k)]

def add(a,b):
    return (a[0]+b[0],a[1]+b[1])

def mult(a,b):
    r,s=a
    t,u=b
    return (r*t-s*u,r*u+s*t)

def scale(a,t):
    return (a[0]*t,a[1]*t)

def conj(a):
    return (a[0],-a[1])

def plus(D,i,z):
    w=add(D.get(i,(0,0)),z)
    if w==(0,0):D.pop(i,None)
    else:D[i]=w

def sgn(u,v):
    if u&v:return 0
    k=0
    while u:
        a=u&-u
        k+=(v&(a-1)).bit_count()
        u^=a
    return 1-2*(k%2)

def wedge(X,Y):
    D={}
    for i,x in X.items():
        for j,y in Y.items():
            if not i&j:plus(D,i|j,scale(mult(x,y),sgn(i,j)))
    return D

def adjoint(g,Y,wrong=False):
    D={}
    for i,x in g.items():
        for j,y in Y.items():
            if i&j==i:
                plus(D,i^j,scale(mult(x if wrong else conj(x),y),sgn(i,j^i)))
    return D

def inner(X,Y):
    a=(0,0)
    for i,x in X.items():a=add(a,mult(conj(x),Y.get(i,(0,0))))
    return a

def norm(X):
    return sum(r*r+s*s for r,s in X.values())

full=(1<<12)-1
def comp(X):
    return {i^full:scale(conj(x),sgn(i,i^full)) for i,x in X.items()}

def raw_test():
    g={i:((11*i)%7-3,(19*i)%5-2) for i in indices(2)}
    X={i:((7*i)%11-5,(13*i)%7-3) for i in indices(4)}
    GX=wedge(g,X)
    assert inner(GX,GX)==inner(X,adjoint(g,GX))
    assert inner(X,adjoint(g,GX,True))!=inner(GX,GX)
    def remove(i,V):return adjoint({1<<i:(1,0)},V)
    # [L_g^*,L_g] expectation via one-body densities in a nonadapted basis.
    G=[remove(i,g) for i in range(12)]
    U=[remove(i,X) for i in range(12)]
    corr=(0,0)
    for i in range(12):
        for j in range(12):
            corr=add(corr,mult(inner(G[i],G[j]),inner(U[j],U[i])))
    assert corr[1]==0 and corr[0]>0
    delta=norm(GX)-norm(adjoint(g,X))
    assert delta==norm(g)*norm(X)-corr[0]
    assert delta!=norm(g)*norm(X)+corr[0]
    assert wedge(GX,GX)==wedge(wedge(X,X),wedge(g,g))
    XX=wedge(X,X)
    assert wedge(XX,comp(XX))[full]==(norm(XX),0)
    assert 5*norm(XX)<=12*norm(X)**2
    print("complex test: squared creation and removal norms",norm(GX),norm(adjoint(g,X)))
    print("one-body correction",corr[0],"wrong signs and missing conjugation rejected")

def paired():
    g={3<<(2*i):p for i,p in enumerate([(1,0),(0,1),(-1,0),(0,-1),(0,1),(1,0)])}
    X={i:(r//2,s//2) for i,(r,s) in wedge(g,g).items()}
    assert norm(X)==15 and norm(g)==6
    XX=wedge(X,X)
    assert norm(XX)*5==12*norm(X)**2
    triple=wedge(XX,X)[full]
    assert sum(x*x for x in triple)==90**2
    # Test (3) on all 495 columns including the phase.
    for i in indices(4):
        val=wedge(XX,{i:(1,0)}).get(full,(0,0))
        assert scale(val,15)==mult(triple,conj(X.get(i,(0,0))))
    assert 3*norm(adjoint(g,X))==5*norm(g)*norm(X)
    assert 3*norm(wedge(g,X))==6*norm(g)*norm(X)
    for i in range(12):
        for j in range(12):
            assert inner(adjoint({1<<i:(1,0)},X),adjoint({1<<j:(1,0)},X))==((5 if i==j else 0),0)
    psi=comp(X)
    assert norm(psi)==15
    assert sum(norm(adjoint({i:(1,0)},psi)) for i in indices(4))==70*15
    assert 5*norm(adjoint(X,psi))==12*norm(psi)*norm(X)
    print("paired phase test: 495 extremal entries, 144 one-body entries, trace 70 and squared value 12/5")

if __name__=="__main__":
    raw_test()
    paired()
