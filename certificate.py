from sympy import Poly, symbols, Rational as Q
s,t=symbols("s t")
A=Q(163,500)
B=Q(9,40)
C=Q(7,20)
x=s*s
a=1+x-t
f=Q(2041,500)*s-t-Q(15,7)*a
e=f+Q(2,7)*a
P=(B-A*t)*(1+x)+Q(16,125)*t
def poly(d,r):
    z=1+x+r*r
    return ((x*P+t*(1+x)*C*d)*z-t*(1+x)*a*(x*z-Q(16,25)*s*r)).expand()
tests=[f,-a,x/4-t,P,Q(64,625)-x*(1+x),poly(0,Q(11,10)),poly(e,Q(11,10)),poly(e,Q(13,10))]
from math import comb,lcm
def init(v):
    P=Poly(v.subs({s:Q(71,78)*s,t:2*t}),s,t)
    assert P.degree(s)<=8 and P.degree(t)<=2
    c=[[sum(d*Q(comb(i,h)*comb(j,k),comb(8,h)*comb(2,k))
            for (h,k),d in P.terms()) for j in range(3)] for i in range(9)]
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
        if k<3 and min(map(min,B))>0 or k>3 and min(map(min,B))>=0 and min(map(min,S[3]))>=0:
            counts[k,n]+=1
            return
    assert n<18
    for H in zip(*map(divide,S)):rec(H,n+1)
rec(list(map(init,tests)),0)
print("terminal boxes",sum(counts.values()),"max bisections",max(n for k,n in counts))
