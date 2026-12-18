"""Rebuild the ten-row relation from split norms and parity. Fractions only."""
from math import comb as C
from fractions import Fraction as Q


def evaluate(m,v):
    N=2*m
    b=N-12
    e,a,p,q,*S=v
    S.append(e)
    # S[i] = squared wedge norms after i removals from the six-form.
    H=[sum((-1)**i*C(i,6-j)*S[i] for i in range(6-j,7)) for j in range(7)]
    F=2*(e-a+p)-q
    f=Q(400*C(m,6),C(m,3)**2)
    def projected(i):
        return sum(Q((-1)**(j-i)*C(j,i)**2,C(7+i+j,j-i))*H[j] for j in range(i,7))
    # Traces with the 2-particle reduction of the complementary form.
    t0=e
    t1=6*e-a
    t2=15*e-5*a+p
    d=C(N-6,2)
    tr=d*t0-(N-7)*t1+t2
    r=Q(4*(m-3),m)
    s=Q(C(3,2),C(m-3,2))
    G=(S[2]-Q(225,d)*F)/f+(15-s*d)**2*e/d-(p-2*s*t2+s*s*tr)/r
    M3=q-Q(16,N-4)*p+Q(100,C(N-3,2))*a-Q(400,C(N-2,3))*e
    return [2*a+H[1]-6*e,S[0]-F,H[5]-2*H[6],F-f*e,
            S[1]-Q(36,b+6)*S[0],projected(1),projected(3),a-Q(36,N)*e,M3,G]


def eliminate(rows):
    # Normalize the first coefficient to -30, solve the remaining equations.
    h=[[Q(z) for z in r[1:]]+[Q(30)*r[0]] for r in rows]
    for p in range(9):
        i=next(j for j in range(p,10) if h[j][p])
        h[p],h[i]=h[i],h[p]
        h[p]=[t/h[p][p] for t in h[p]]
        for j in range(10):
            if j!=p:h[j]=[x-h[j][p]*y for x,y in zip(h[j],h[p])]
    assert not any(h[9])
    return [Q(-30)]+[r[-1] for r in h[:9]]


def control(m):
    rows=[evaluate(m,[int(i==j) for i in range(10)]) for j in range(10)]
    L=eliminate(rows)
    t=m-7
    A=9132+t*(8257+t*(2744+t*(401+22*t)))
    B=3547+t*(3132+t*(1020+t*(147+8*t)))
    target=[-30,9+Q(45,m-3),Q(9,13),Q(A,(m-4)*(2*m-7)*(m-3)**2),
            Q(5,2),Q(119,2),Q(504,55),Q(16*B,(m-2)*(2*m-3)*(m-3)**2),
            Q(2*(m-6)*(m-5)*(m-1),(m-4)*(m-3)**2),
            Q(16*(m-5)*(m-4)*(m-3),m*(m-1)*(m-2))]
    assert L==target and min(L[3:])>0
    def cancels(z):return not any(sum(u*v for u,v in zip(r,z)) for r in rows)
    assert cancels(L)
    for j in range(10):
        w=L.copy();w[j]+=1
        assert not cancels(w)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    grid=list(range(7,32))+[64,500,10**6]
    for m in grid:control(m)
    print('ten coefficients recovered at',len(grid),'dimensions, rejecting',10*len(grid),'perturbations')
