"""Bivariate certificates for the two mixed triples in twenty-four orbitals."""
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

def verify(F,l1,l2,alpha,beta,q,K,rho,top,total):
    p = alpha**2*x+2*alpha*beta
    cut = (q-2*alpha*beta)/alpha**2
    assert 0<cut<top
    M = t+total*a
    d = t-1+l2*a
    D = K*(1-t)-t*p*d
    G = D*(1+l1*a)+t*(q-p)*(F*x-(1+l1*a)*d)
    L = K*(1-t)-t*q*d
    J = t*(p-q)
    outside = [-a,2*x/11-t,4*F*x-M**2]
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
    for low,lo,hi,tests in [(True,0,cut,[D,G,G-rho*a,G+2*D]),
                            (False,cut,top,[2*L-J*M,L**2-L*J*M+J**2*F*x])]:
        visit([init(v,lo,hi) for v in outside+tests],0)
    return sum(counts.values()),max(counts)

def trial(b,u,v):
    u,v=Q(u),Q(v)
    f0=Q(60 if b==3 else 70,11)
    f=f0*u
    l=((38 if b==3 else 41)*v-2)/(6*v+9)
    if b==3:
        l1=Q(1)
        l2=min(l-1,Q(169,20)/f)
        alpha,beta,rho=Q(4,5),Q(1,5),Q(1,3)
        H=(2*alpha-3/f)*(f-1)+30*beta-45*beta**2-12/f-3
        q=(2*alpha+4/f)/3
    else:
        l1=min(l-Q(7,5)/v,Q(169,20)/f)
        l2=min(l-Q(6,5)/v,Q(980441,93150)/f)
        alpha,beta,rho=Q(3,2),Q(1,4),Q(1,2)
        H=(2*alpha-5/f)*(f-1)+56*beta-66*beta**2-18/f-10
        q=1+2/f
    K=(H-Q(1,10))/12
    return verify(f,l1,l2,alpha,beta,q,K,rho,Q(1),min(l,l1+l2))

def bands(b):
    if b==3:
        endpoints=[100,102,104,107,110]
        den=100
    else:
        endpoints=[200,202,204,206,208,210,211,212,213,214,215,216,217,218,226]
        den=200
    return [(Q(l,den),Q(r,den)) for l,r in zip(endpoints,endpoints[1:])]

if __name__=='__main__':
    for b in (3,4):
        data=[trial(b,u,v) for u,v in bands(b)]
        print("b",b,"terminal boxes by band",[x for x,y in data])
        print(len(data),"bands,",sum(x for x,y in data),"boxes, maximum depth",max(y for x,y in data))
