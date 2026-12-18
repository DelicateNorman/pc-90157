"""Supplementary transfer and algebra checks for uniform789."""
from itertools import permutations
from fractions import Fraction as R
from math import comb as C
from sympy import symbols, Rational, Poly, cancel, fraction


def even_det(k,m):
    l=m-4-k
    V=[]
    for s in range(0,9,2):
        T=[sum((-1)**i*C(8-s,i)*C(2*l-s,i)*C(s,h-i)
               for i in range(h+1)) for h in range(9)]
        Q=[R(0)]*9
        for i in reversed(range(9)):
            Q[i]=R(T[i])-sum(C(h,i)**2*Q[h]/C(2*k+2*h,h-i) for h in range(i+1,9))
        V.append([1,*Q[1::2]])
    z=R(0)
    for p in permutations(range(5)):
        w=R(1)
        for i,j in enumerate(p):w*=V[i][j]*(-1)**sum(u>j for u in p[:i])
        z+=w
    return z

def certify(k,base):
    # The transfer coordinate matrix has entries of degree <=8 in the four
    # nonconstant columns. Check all 33 differences, including zero tails.
    values=[even_det(k,m) for m in range(base,base+33)]
    lead=values[0]
    count=0
    while values:
        assert lead!=0 and values[0]*lead>=0
        count+=int(values[0]!=0)
        values=[y-x for x,y in zip(values,values[1:])]

    x=symbols('x')
    n=x+base
    z=n-k-4
    def pos(expr):
        a,b=fraction(cancel(expr))
        for p in a,b:
            t=Poly(p,x)
            assert t.nth(0)*t.LC()>0 and all(c*t.LC()>0 for c in t.coeffs())
        assert a.subs(x,0)*b.subs(x,0)>0
    def g(i):return cancel(i*(n-i)/(n-1))
    def d(i):return cancel((i+1)*(n-i)/n)
    def mean(i):return cancel(i*(2*i-1)/(n*(2*n-1)))
    sigma=1-Rational(26,5)/n
    eta=1-9/n
    w=3*sigma/(2-sigma)
    j=(4,k,z)
    odds=[i/(n-i) for i in j]
    p=[i*(i-1)/((n-i)*(n-i-1)) for i in j]
    p0,p1,p2=p
    pos(2*odds[0]*odds[1]*odds[2]-sigma*(1-sigma))
    pos(sigma*sigma-p0*p1)
    pos(sigma*(sigma*sigma-p0*p1)-p2*(sigma*(p0+p1)+2*p0*p1))
    r=((w-eta)/2)**2
    pos(w-eta)
    pos(eta-r)
    pos(((eta-r)/(1-r))**2-odds[0]*odds[2])

    # Derive the comparison from the difference of scalar means.
    L=1-1/(n*(2*n-1))
    b=4*z/(n-k-1)
    S=cancel(1-b/g(4))
    T=cancel(1-b/g(z))
    beta=d(n-k)/d(z)
    r0=cancel(g(k)-beta*T*g(z))
    pos(r0)
    delta=cancel((beta*mean(4+k)-mean(k))/(r0*L))
    a=cancel(beta*b/r0)
    assert cancel(a+delta-1)==0
    for u in (S,1-S,T,1-T,delta,a):pos(u)
    mass=k*(2*k-1)/g(k)
    gap=cancel((1-eta**2)*k/(2*k+1)/d(k)/L)
    U=1-gap
    V=cancel((U+delta*mass)/(2-a))
    Z=cancel(a*V+delta*mass)
    # Exact upper envelope from the separate bounds, not a fitted marginal.
    pos(1-(1-S)*(1-T)*U-(S+T-2*S*T)*V-S*T*Z)
    print(k,base,count,'nonzero determinant differences; upper envelope strictly below one')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    certify(8,350)
    certify(9,200)
