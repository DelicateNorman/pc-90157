"""Independent exact grid-to-Bernstein replay, standard library. Run with assertions."""
from fractions import Fraction as Q
from math import comb, lcm
from collections import Counter

def inverse(n):
    # Evaluate the degree-n Bernstein basis at j/n. Invert over Q.
    A = [[Q(comb(n,k)*j**k*(n-j)**(n-k),n**n) for k in range(n+1)]
         +[int(j==k) for k in range(n+1)] for j in range(n+1)]
    for i in range(n+1):
        A[i] = [Q(v,A[i][i]) for v in A[i]]
        for j in range(n+1):
            if j!=i:
                A[j] = [a-A[j][i]*b for a,b in zip(A[j],A[i])]
    inv = [r[n+1:] for r in A]
    scale = lcm(*(v.denominator for r in inv for v in r))
    return [[int(v*scale) for v in r] for r in inv]

def leaves(left,right,lo,hi,depth):
    # Re-evaluate polynomials from scratch on this rectangle.
    def values(s,t):
        x=s*s
        h=1+x
        a=h-t
        need=Q(2041,500)*s
        E=need-t-Q(13,7)*a
        R=Q(9,40)-Q(163,500)*t+Q(16,125)*t/h
        def gap(r,active):
            loL=Q(8,5)*s*r/(h+r*r)
            v=R*x-t*(x-Q(2,5)*loL)*a
            if active:
                v+=Q(7,20)*t*E
            return v*h*(h+r*r)
        return [a,4*t-x,t+Q(15,7)*a-need,R*h,
                Q(64,625)-x*h,gap(Q(11,10),False),gap(Q(11,10),True),gap(Q(13,10),True)]
    v=[values(left+(right-left)*j/ns,lo+(hi-lo)*k/nt)
       for j in range(ns+1) for k in range(nt+1)]
    for idx,col in enumerate(zip(*v)):
        outside=idx<3
        if outside and max(col)>=0:
            continue
        if not outside and min(col)<0:
            if idx==3:break
            continue
        den=lcm(*(c.denominator for c in col))
        u=iter(int(c*den) for c in col)
        mat=[[next(u) for k in range(nt+1)] for j in range(ns+1)]
        tmp=[[sum(a*b for a,b in zip(row,w)) for w in T] for row in mat]
        vals=[sum(a*b for a,b in zip(w,column)) for w in S for column in zip(*tmp)]
        if outside and max(vals)<0:
            counts['outside']+=1
            return
        if not outside:
            if min(vals)<0 and idx==3:break
            if min(vals)>=0 and idx!=3:
                counts['proved']+=1
                return
    assert depth<24
    if depth%2==0:
        m=(left+right)/2
        leaves(left,m,lo,hi,depth+1)
        leaves(m,right,lo,hi,depth+1)
    else:
        m=(lo+hi)/2
        leaves(left,right,lo,m,depth+1)
        leaves(left,right,m,hi,depth+1)

ns,nt=9,3
S,T=inverse(ns),inverse(nt)
counts=Counter()
leaves(Q(0),Q(71,78),Q(0),Q(2),0)
print("interpolation replay",dict(counts))
from fractions import Fraction as Q
x=Q(71,78)**2
h=1+3*x/4
e=Q(4,7)*h
F=1+Q(27,2)*(Q(16,125)+Q(9,40))-6*Q(163,500)+Q(7,20)*e
print("H, e, F, gap",h,e,F,Q(25,6)-F,float(F))
assert F<Q(25,6)
