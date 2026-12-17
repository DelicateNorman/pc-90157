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
        a=s+1-t
        if case==245:
            f=Q(63,11)
            p=(9*s+3)/4
            q=1+2/f
            m=t+Q(67,27)*a
            d=(35*s+8*(1-t))/27
            b=1+Q(32,27)*a
            k=Q(16,25)
            adjust=a/2
        else:
            f=Q(56,11)
            p=s+Q(2,5)
            q=(2+4/f)/3
            m=t+7*a/3
            d=(4*s+1-t)/3
            b=1+a
            k=Q(1,3)
            adjust=a/3
        r=f*s
        v=k*(1-t)
        H=v-t*p*d
        L=v-t*q*d
        J=t*(p-q)
        if right<=cut:
            assert J<=0
            G=b*L-J*r
            return a,t-s/5,m*m-4*r,H,G,G-adjust
        assert left>=cut and J>=0
        return a,t-s/5,m*m-4*r,2*L-J*m,L*(L-J*m)+r*J*J
    v=[values(left+(right-left)*j/ns,lo+(hi-lo)*k/nt)
       for j in range(ns+1) for k in range(nt+1)]
    for idx,col in enumerate(zip(*v)):
        outside=idx<3
        if outside and max(col)>=0:
            continue
        if not outside and min(col)<0:
            if left>=cut:break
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
            if min(vals)<0 and left>=cut:break
            if min(vals)>=0 and (idx==4 or right<=cut):
                counts['proved']+=1
                return
    if depth>=23:raise ArithmeticError("undecided box")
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
for case,cut,upper in [(245,Q(151,567),Q(77,100)),(236,Q(37,70),Q(9,10))]:
    counts=Counter()
    leaves(Q(0),cut,Q(0),Q(2),0)
    leaves(cut,upper,Q(0),Q(2),0)
    print(case,"interpolation replay",dict(counts))
