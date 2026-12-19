"""Exact complex checks for the additional Gram and examples at each band endpoint."""
from fractions import Fraction as Q
from integer import inner
from split import mm, star, lin


def example(m,h):
    # Superpose pairing on m-1 pairs and a determinant with 32 singles.
    a=16-Q(240,m-1)
    v=Q(240,(m-1)*(m-2))
    z=16-Q(240*m+h,m*m)
    for j in (-1,0,1):
        p=z/a+Q(j,10**12)
        assert 0<p<1
        first=p*a
        assert p*v+1-p<1<first
        assert (first>z)-(first<z)==j


def gram(m,h,y):
    z=16-Q(240*m+h,m*m)
    W={(0,0):(2,2),(1,0):(2,-2),(2,1):(0,1)}
    D=mm(star(W),W)
    F=mm(W,star(W))
    assert D=={(0,0):(16,0),(1,1):(1,0)}
    I={(i,i):(1,0) for i in range(5)}
    phi=mm(lin((y,I),(-1,F)),lin((z,I),(-1,F)))
    T=lin((y+z,{(i,i):(1,0) for i in range(3)}),(-1,D))
    A=[]
    for i in (1,2):
        E={(0,0):(i,0),(0,1):(3,i),(1,0):(3,-i),(1,1):(5-i,0)}
        B=mm(W,mm({(0,0):(Q(1,16),0),(1,1):(1,0)},E))
        B[3,2]=(3*i,1-i)
        assert mm(star(W),B)==E and star(E)==E
        assert mm(D,E)!=mm(E,D)
        A.append((B,E))
    a=[]
    for B,E in A:
        for U,V in A:
            direct=inner(B,mm(phi,U))[0]
            other=y*z*inner(B,U)[0]-inner(E,mm(T,V))[0]
            assert direct==other
            a.append(other)
    assert a[1]==a[2] and a[0]>0 and a[0]*a[3]>a[1]**2
    # A squared singular value 9 in the excluded interval gives a negative test.
    W={(0,0):(0,3)}
    B={(0,0):(0,1)}
    E=mm(star(W),B)
    assert y<9<z and y*z*inner(B,B)[0]-(y+z-9)*inner(E,E)[0]<0


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    n=g=0
    for m in range(130,196):
        for h in (600,800,1150,1500,1800,2000,2500):
            example(m,h)
            n+=1
        for h,x in ((800,26),(1150,30),(1500,36),(1800,42),(2000,45),(2500,51)):
            gram(m,h,Q(x,10))
            g+=1
    print('endpoints, perturbations, complex Grams, gap violations',n,2*n,g,g)
