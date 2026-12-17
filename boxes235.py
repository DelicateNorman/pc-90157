"""Exact scalar check for the (2,3,5) paper. Run with assertions enabled."""
from sympy import Poly,symbols,Rational as Q
x,t=symbols("x t")
w=1-t
a=x+w
d=(5*x+w)/4
M=t+Q(9,4)*a
F=Q(14,3)
D=Q(11,40)*w-t*(a/4+x*d)
G=D*(1+a)+t*(Q(1,2)-x)*(F*x-(1+a)*d)
L=Q(11,40)*w-t*(a/4+d/2)
J=t*(x-Q(1,2))
tests=[-a,2*x/9-t,4*F*x-M*M,D,G,G+5*D,2*L-J*M,L**2-L*J*M+J**2*F*x]
from math import comb,lcm
def init(v):
    P=Poly(v.subs({x:(x+branch)/2,t:2*t}),x,t)
    assert P.degree(x)<=4 and P.degree(t)<=4
    c=[[sum(d*Q(comb(i,h)*comb(j,k),comb(4,h)*comb(4,k))
            for (h,k),d in P.terms()) for j in range(5)] for i in range(5)]
    z=lcm(*(int(x.q) for row in c for x in row))
    return [[int(z*x) for x in row] for row in c]
def split1(row):
    v=list(row)
    l=[]
    h=[]
    while v:
        m=1<<(len(v)-1)
        l.append(v[0]*m)
        h.append(v[-1]*m)
        v=[a+b for a,b in zip(v,v[1:])]
    return l,h[::-1]
def divide(A):
    return [list(zip(*v)) for v in zip(*(split1(r) for r in A))]
from collections import Counter
counts=Counter()
def rec(S,n):
    for k,B in enumerate(S):
        if (k<3 and min(map(min,B))>0 or branch==0 and 3<=k<=5 and min(map(min,B))>=0 or branch==1 and k==6 and min(map(min,B))>=0 and min(map(min,S[7]))>=0):
            counts[k,n]+=1
            return
    assert n<17
    for H in zip(*map(divide,S)):rec(H,n+1)
for branch in (0,1):
    rec(list(map(init,tests)),0)
print("terminal boxes",sum(counts.values()),"max bisections",max(n for k,n in counts))
