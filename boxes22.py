"""Bivariate certificates for the two mixed triples in twenty-two orbitals."""
from collections import Counter
from math import comb, lcm
from sympy import symbols, Rational as Q, Poly

x,t = symbols('x t')
a = 1+x-t

def init(expr,lo,hi):
    P = Poly(expr.subs({x:lo+(hi-lo)*x,t:2*t}),x,t)
    assert P.degree(x)<=4 and P.degree(t)<=4
    rows = [[sum(v*Q(comb(i,j)*comb(k,l),comb(4,j)*comb(4,l))
                 for (j,l),v in P.terms()) for k in range(5)] for i in range(5)]
    scale = lcm(*(int(v.q) for row in rows for v in row))
    return [[int(scale*v) for v in row] for row in rows]

def split(row):
    left,right = [],[]
    while row:
        scale = 2**(len(row)-1)
        left.append(scale*row[0])
        right.append(scale*row[-1])
        row = [a+b for a,b in zip(row,row[1:])]
    return left,right[::-1]

def bisect(A):
    # Transpose after a split, changing the axis for the next round.
    return [list(zip(*side)) for side in zip(*(split(row) for row in A))]

def verify(label,F,l1,l2,alpha,beta,q,K,rho,top):
    p = alpha**2*x+2*alpha*beta
    cut = (q-2*alpha*beta)/alpha**2
    assert 0<cut<top
    M = t+(l1+l2)*a
    d = t-1+l2*a
    D = K*(1-t)-t*p*d
    G = D*(1+l1*a)+t*(q-p)*(F*x-(1+l1*a)*d)
    L = K*(1-t)-t*q*d
    J = t*(p-q)
    outside = [-a,x/5-t,4*F*x-M**2]
    counts = Counter()
    def visit(arrays,n):
        limits = [min(map(min,A)) for A in arrays]
        if (max(limits[:3])>0 or
            (low and max(limits[3:])>=0) or
            (not low and min(limits[3:])>=0)):
            counts[n]+=1
            return
        if n>=21:
            raise ArithmeticError("undecided box")
        for child in zip(*map(bisect,arrays)):
            visit(child,n+1)
    for low,lo,hi,tests in [(True,0,cut,[D,G,G-rho*a]),
                            (False,cut,top,[2*L-J*M,L**2-L*J*M+J**2*F*x])]:
        visit([init(v,lo,hi) for v in outside+tests],0)
    print(label,"split",cut,"terminal boxes",sum(counts.values()),"max bisections",max(counts))

if __name__=="__main__":
    verify(245,Q(63,11),Q(32,27),Q(35,27),Q(3,2),Q(1,4),
           Q(85,63),Q(16,25),Q(1,2),Q(77,100))
    verify(236,Q(56,11),1,Q(4,3),Q(1),Q(1,5),
           Q(13,14),Q(1,3),Q(1,3),Q(9,10))
