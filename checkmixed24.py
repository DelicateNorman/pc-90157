"""Exact boundary, moment, and transfer checks for mixedcuts24.md."""
from math import comb
from itertools import permutations
from random import Random
from fractions import Fraction as Q
from integer import norm, wedge, adjoint, inner
from split import lin
from balanced24 import directions, paired
from six import density, basis

def mixed(X,Y,b):
    n=norm(X)*norm(Y)
    T=[]
    for j in range(5):
        r,i=inner(density(X,j),density(Y,j))
        assert not i
        T.append(Q(r,n))
    _,t,p,r,B=T
    assert B==Q(norm(adjoint(X,Y)),n)>0 and 16*B<=(28-2*b)*r
    assert adjoint(X,Y)!=adjoint(X,Y,True)
    S=Q(sum(norm(wedge(X,adjoint(basis(i),Y))) for i in directions),n)
    F=Q(norm(wedge(X,Y)),n)
    assert F==1-t+p-r+B
    expected=18-11*t+5*p-4*B+10*F if b==4 else 12-7*t+3*p-2*B+3*F
    assert S==expected and S!=expected+4*B
    print("mixed b",b,"F, S, B, removal slack",F,S,B,(28-2*b)*r-16*B)
    return F


def examples(b):
    rng=Random(b+246)
    def random_form(d):
        return {sum(1<<i for i in rng.sample(range(24),d)):
                (rng.randint(-4,4),rng.randint(-4,4)) for _ in range(97)}
    X=random_form(4)
    Y=lin((1,random_form(2*b)),(1,wedge(X,basis(2**(2*b-4)-1))))
    assert mixed(X,Y,b)<5
    X,Y,Z=map(paired,(2,b,10-b))
    F=Q(60 if b==3 else 70,11)
    assert mixed(X,Y,b)==F
    for A,B in [(X,Z),(Y,Z)]:
        assert norm(wedge(A,B))==F*norm(A)*norm(B)
    g=paired(1)
    assert norm(adjoint(g,X))==Q(11,6)*norm(g)*norm(X)
    for A,d in [(Y,b),(Z,10-b)]:
        assert norm(wedge(g,A))==Q((d+1)*(12-d),12)*norm(g)*norm(A)
    for g in [g,basis(3),basis(5),{3:(-1,0),80:(1,1),768:(0,2)}]:
        H=wedge(g,X)
        for A,B in [(Y,Z),(Z,Y)]:
            assert norm(wedge(H,B))*norm(A)==F*norm(adjoint(g,A))*norm(X)*norm(B)
    print("b",b,"all three paired cuts and both transfers passed")
def constants(b):
    c=10-b
    B,C=[Q((i+1)*(12-i),12) for i in (b,c)]
    F0=Q(60 if b==3 else 70,11)
    assert B*C==F0*Q(11,6)
    assert all(Q(comb(i+j,i)*comb(i+k,i),comb(12,i))==F0
               for i,j,k in permutations((2,b,c)))
    cap=Q(comb(20,2)*comb(24-2*b,2),276*comb(2*c,2))*(Q(56,11) if b==3 else Q(63,11))
    top=Q(11,10) if b==3 else Q(113,100)
    assert cap/F0<top
    A,l,j,k,n=(12,7,3,2,3) if b==3 else (18,11,5,4,10)
    assert [comb(2*b-i,2) for i in range(5)]==[A+n,l+n,j+n,n,n-k]
    gamma=1-Q(16,28-2*b)
    alpha,beta=(Q(4,5),Q(1,5)) if b==3 else (Q(3,2),Q(1,4))
    assert 2*alpha-j/F0>0 and (k+j*gamma)/cap-2*gamma*alpha>0
    assert 2*alpha*F0**2+A-j>4*(l-j)
    m=38 if b==3 else 41
    def L(R):
        return (m*R-2)/(6*R+9)
    assert L(Q(1))==Q(12 if b==3 else 13,5)
    # Both sides cubic; compare at four distinct points.
    for R in (Q(1),Q(11,10),Q(113,100),Q(6,5)):
        assert C-B+L(R)+(Q(1,3)+3*L(R)/2)/R==2*C
        G=(6*R+9)**2*(24*C*C*R/11-(C-B+Q(2,11)+20*L(R)/11)**2)
        u,v,d=(17600,20006,121) if b==3 else (77616,98622,484)
        assert G==(6*R-11)*(u*R*R-v*R+11)/d
    assert u-v+11<0 and u*top*top-v*top+11<0 and 6*top<11
    h=Q(57241,10000) if b==3 else Q(34593,5000)
    rhs=Q(169,20)+(h if b==3 else Q(980441,93150))
    assert h>F0 and h*L(h/F0)>rhs
    print("b",b,"cap",cap,"comparison test margin",h*L(h/F0)-rhs)

if __name__=="__main__":
    for b in (3,4):
        constants(b)
        examples(b)
