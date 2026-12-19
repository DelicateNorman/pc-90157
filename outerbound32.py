"""Rational tangent lines and a monotone bound for sums of leading coefficients."""
from fractions import Fraction as Q
from math import isqrt,comb,ceil
R=10**10
def up(x):
    assert x>=0
    return Q(isqrt(int(R*R*x))+1,R)

def direction(m,d,P):
    t=1-Q(2,m-15)
    def N(x):return (x+t*d)*x*(1-x)
    def D(x):return d*d*(t+(1-t)*x)-(2*d-1)*x*x
    assert D(P)>0
    u=N(P)/D(P)
    slope=(P*(1-P)+(P+t*d)*(1-2*P)-u*(d*d*(1-t)-2*(2*d-1)*P))/D(P)
    assert slope>0
    def G(x):return (u+slope*(x-P))*D(x)-N(x)
    assert G(P)==0 and G(0)>0 and G(1)>0
    return u

def slopes(u):
    blocks=[]
    for a,b in zip(u,u[1:]):
        blocks.append([b-a,1])
        while len(blocks)>1 and blocks[-1][0]*blocks[-2][1]>blocks[-2][0]*blocks[-1][1]:
            v,n=blocks.pop()
            blocks[-1][0]+=v
            blocks[-1][1]+=n
    return [q/n for q,n in blocks for _ in range(n)]


def active(n):
    m=50
    assert 46<=n<=m
    price=[100,102,150,223,335][m-n]
    r=Q(price,100)
    E=Q(18,m)**2
    vals=[]
    for w in range(2*(m-n)+1):
        for l in range(1+(32-w)//2):
            cost=Q(comb(n,l),comb(m,16)) if w in (0,2,2*(m-n)) and 2*l==32-w else Q(0)
            vals.append((Q(l*(n-31+w+l),n)+r*(E-cost),w,l))
    return max(vals)


def bound(h,g):
    m=50
    d=16-Q(240*m+h,m*m)
    assert d>10 and 0<g<=700
    u=[Q(0)]
    for n in range(1,m+1):
        p=min(Q(16,n),Q(16,m)+up(Q(g*(m-n)*n,2000*m))/n)
        if p>Q(12,25):c=n*up(1/(4*(d-1)))
        else:c=n*up(direction(m,d,p))
        if n>=46:
            A,_,_=active(n)
            c=min(c,up(n*A/d))
        u.append(c)
    for n in range(m-1,0,-1):u[n]=min(u[n],u[n+1])
    v=slopes(u)
    assert len(v)==m and v[-1]>=0 and all(sum(v[:j])>=u[j] for j in range(1,m+1))
    assert all(x>=y for x,y in zip(v,v[1:]))
    value=sum(x*x for x in v)
    assert value<1
    return ceil(10**9*value)


if __name__=='__main__':
    for h,g in [(910,700),(990,520),(1060,405),(1100,330),(1140,245)]:print(h,g,bound(h,g))
