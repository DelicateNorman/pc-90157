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
    def values(s,t):
        a=1-t+s
        m=t+Q(9,4)*a
        d=t-1+Q(5,4)*a
        r=Q(14,3)*s
        v=Q(11,40)*(1-t)-t*a/4
        H=v-t*s*d
        K=(1+a)*(v-t*d/2)+t*(Q(1,2)-s)*r
        L=v-t*d/2
        J=t*(s-Q(1,2))
        if right<=Q(1,2):
            return a,t-2*s/9,m*m-4*r,H,K,K+5*H
        assert left>=Q(1,2)
        return a,t-2*s/9,m*m-4*r,2*L-J*m,L*(L-J*m)+r*J*J
    v=[values(left+(right-left)*j/ns,lo+(hi-lo)*k/nt)
       for j in range(ns+1) for k in range(nt+1)]
    for idx,col in enumerate(zip(*v)):
        outside=idx<3
        if outside and max(col)>=0:
            continue
        if not outside and min(col)<0:
            if left>=Q(1,2):break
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
            if min(vals)<0 and left>=Q(1,2):break
            if min(vals)>=0 and (idx==4 or right<=Q(1,2)):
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

ns,nt=5,5
S,T=inverse(ns),inverse(nt)
counts=Counter()
leaves(Q(0),Q(1,2),Q(0),Q(2),0)
leaves(Q(1,2),Q(1),Q(0),Q(2),0)
print("interpolation replay",dict(counts))
