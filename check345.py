"""Exact tests of the 22-to-24 lift, tilted pairs and odd projection."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb,factorial
from integer import norm, adjoint, wedge, inner, sgn, mult, plus, scale
from split import lin
from six import basis

phases=[(1,0),(0,1),(-1,0),(0,-1)]
def powers(start,number,k):
    return {sum(3<<(start+2*j) for j in J):phases[sum(J)%4]
            for J in combinations(range(number),k)}

def volume(A,B,n):
    v={}
    for i,c in A.items():
        j=i^((1<<n)-1)
        if j in B:plus(v,1,scale(mult(c,B[j]),sgn(i,j)))
    return norm(v)

def tilt():
    base=powers(4,10,1)
    ef=basis(3)
    uv=basis(12)
    C=powers(4,10,3)
    D=wedge(uv,powers(4,10,2))
    for a,b,m in [(0,1,1),(3,4,5),(5,12,13),(1,0,1)]:
        # m times the tilted equal-weight two-form in the note.
        g=lin((a,ef),(a,uv),(b,basis(5)),(-b,basis(10)),(m,base))
        h=wedge(g,g)
        W=wedge(h,h)
        c=m**4*factorial(4)
        assert norm(W)==495*c*c
        out=adjoint(ef,W)
        assert lin((m,out))==lin((a*c,C),(m*c,D))
        assert norm(out)<=165*c*c
        assert norm({i:w for i,w in W.items() if not i&3})<=330*c*c
        if b:
            bad=lin((1,g),(2*b,basis(10)))
            bad2=wedge(bad,bad)
            assert adjoint(ef,wedge(bad2,bad2))!=out
    print("four pair tilts; both projections and sign control passed")

def odd():
    X=powers(0,11,3)
    Y=powers(0,11,4)
    Z=wedge(Y,basis(1<<22))
    P=wedge(X,Y)
    assert norm(P)==Q(245,33)*norm(X)*norm(Y)
    assert volume(P,Z,23)==norm(P)*norm(Z)
    g={1<<i:phases[i%4] for i in range(23)}
    A,B,C=[adjoint(g,V) for V in (X,Y,Z)]
    assert [Q(norm(D),norm(W)) for D,W in [(A,X),(B,Y),(C,Z)]]==[6,8,9]
    assert volume(P,wedge(g,C),23)==81*norm(P)*norm(Z)
    assert Q(sum(v*v for v in inner(Y,C)),15*norm(Y)*9*norm(Z))*23==Q(23,135)
    assert norm(adjoint(Y,Z))==norm(Y)*norm(Z)
    W=lin((1,Y),(1,wedge(X,basis(3<<22))))
    assert norm(W)==495
    assert volume(wedge(W,W),W,24)==9*volume(P,Y,22)==Q(980,99)*norm(W)**3
    print("odd-dimensional example saturates overlap budget; cubic normalization correct")

if __name__=="__main__":
    tilt()
    odd()
