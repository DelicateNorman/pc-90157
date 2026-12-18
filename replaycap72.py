"""Independent: vertices of moment LP on outside counts and actual primitive degrees."""
from itertools import combinations
from fractions import Fraction as Q
from math import comb as C
import sympy as s

def candidate(d):
    m=36-d
    k=12
    levels={}
    for n in range(2*d+1):
        for h in range((2*k-n)%2,2*k-n+1,2):
            pairs=(2*k-n-h)//2
            flat=Q(pairs*(m-h-pairs+1),m)
            overlap=Q(C(m,pairs),C(36,k)) if h==0 and n in (0,2,2*d) and d<=3 else 0
            levels[n,overlap]=max(levels.get((n,overlap),0),flat)
    if not d:
        return (levels[0,1]+8*levels[0,0])/9,'only the mass and overlap constraints'
    best=-1
    supp=None
    for size in (1,2,3):
        for choice in combinations(levels,size):
            old=[]
            for n,c in choice:
                old.append((1,n,c))
            if size<3:old.append((0,0,1))
            mat=s.Matrix(old).T
            rhs=s.Matrix([1,s.Rational(2*d,3),s.Rational(1,9)])
            if mat.rank()!=len(old):continue
            z=s.linsolve((mat,rhs))
            if not z:continue
            weights=list(z)[0]
            if min(weights)<0:continue
            trial=sum(w*levels[v] for w,v in zip(weights,choice))
            if trial>best:best=trial;supp=list(zip(weights,choice))
    return best,supp

def checks():
    x,v=s.symbols("x v")
    a=s.Rational(1,3)
    zeta=s.Rational(23,25)
    lhs=(x-a)**2*v/(2*a)
    rhs=(1-v)*a+zeta*(x-x**2*v/a)
    T=s.cancel(x*s.solve(rhs-lhs,v)[0])
    dT=s.cancel(-T.diff(x))
    for poly in dT.as_numer_denom():
        assert min(s.Poly(poly.subs(x,x+7),x).all_coeffs())>=0
    lim=s.Rational(7714,1000)
    w=s.sqrt(T.subs(x,lim))
    print("component",T)
    cum=[j*w for j in range(32)]
    for d in range(4,-1,-1):
        best,choice=candidate(d)
        cum.append(s.sqrt((36-d)*best))
        print(d,best,choice)
    dif=[a-b for a,b in zip(cum[1:],cum)]
    assert all(u>=v and v>0 for u,v in zip(dif,dif[1:]))
    u=sum(z**2 for z in dif)
    print("direct sum",u.evalf(20))
    assert u<s.Rational(77139,10000)<lim

if __name__=="__main__":checks()
