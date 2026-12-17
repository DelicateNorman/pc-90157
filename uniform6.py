"""Checks for uniform6.md using fractions and Gaussian integers."""
from fractions import Fraction as Q
from math import comb
from random import Random
from integer import norm, wedge, adjoint
from six import density, basis
from split import lin

def constants(m):
    return (Q(20*(m-5)*(m-4)*(m-3),m*(m-2)*(m-1)),
            Q((m-5)*(m-4)*(4*m*m-16*m-25),(m+1)*(2*m-5)*(2*m-3)),
            Q(2*(m-5)*(m-2),(m+1)*(2*m-7)),Q((m-4)*(m-3),m+1))

def identity(m,X):
    p=[Q(norm(density(X,k)),norm(X)**2) for k in range(6)]
    assert p[0]==1 and p[1:3]==p[5:3:-1]
    h=[]
    for i in range(6):
        h.append(p[i]-sum(Q(comb(6-j,i-j)**2,comb(2*m-2*j,i-j))*h[j] for j in range(i)))
    F=Q(norm(wedge(X,X)),norm(X)**2)
    B,a,b,c=constants(m)
    assert min(h)>=0 and F==B+a*h[1]-b*h[3]-c*h[5]
    assert F==2-2*p[1]+2*p[2]-p[3]
    print("m, square, odd components",m,F,h[1::2])
    return F,h

def pair(m):
    phases=[(1,0),(0,1),(-1,0),(0,-1)]
    return {3<<(2*i):phases[i%4] for i in range(m)}

def cube(G):
    return wedge(G,wedge(G,G))

def restriction(X,n):
    g=adjoint(basis(15),X)
    Y={k:x for k,x in X.items() if k&15==0}
    B=lin((Q(2,n-8),adjoint(g,Y)))
    assert B and Y
    for i in range(4,n):
        e=basis(1<<i)
        assert adjoint(adjoint(e,g),Y)==lin((-1,wedge(e,B)))
        assert adjoint(adjoint(e,g),Y)!=wedge(e,B)
    # Deliberately drop the conjugation in the removal by the one-form.
    assert any(adjoint(adjoint(basis(1<<i),g),Y,True)!=
               lin((-1,wedge(basis(1<<i),B))) for i in range(4,n))
    print("all restriction signs and wrong-conjugation control passed")

def run():
    rng=Random(6512)
    for m in (12,13,18):
        X={sum(1<<i for i in rng.sample(range(2*m),6)):
             (rng.randint(-4,4),rng.randint(-4,4)) for _ in range(45)}
        F,h=identity(m,X)
        assert min(h[1::2])>0
        B,a,b,c=constants(m)
        assert F!=B+a*h[1]-b*h[3]+c*h[5]
        assert Q(comb(2*m-4,6),comb(2*m,6))>Q(3,m)
    # Uniform sum of disjoint determinants versus paired, then tilted.
    Y={63<<(6*i):p for i,p in enumerate([(1,0),(0,1),(-1,0),(0,-1)])}
    F,h=identity(12,Y)
    assert h[1]==0 and h[3]+h[5]>0 and F<constants(12)[0]
    G=pair(12)
    X=cube(G)
    F,h=identity(12,X)
    assert F==constants(12)[0] and h[1::2]==[0,0,0] and h[4]>0
    restriction(X,24)
    G[3]=(2,0)
    F,h=identity(12,cube(G))
    assert h[1]>0 and h[3]+h[5]>0 and F<constants(12)[0]

if __name__=="__main__":
    run()
