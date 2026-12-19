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


def bound(h,g):
    m=51
    d=16-Q(240*m+h,m*m)
    assert d>10 and 0<g<=550
    eta=Q(19,m)
    u=[Q(0)]
    for n in range(1,m+1):
        p=min(Q(16,n),Q(16,m)+up(Q(g*(m-n)*n,2000*m))/n)
        if p>Q(12,25):c=n*up(1/(4*(d-1)))
        else:c=n*up(direction(m,d,p))
        if n>=47:
            gap=1 if n==m else 1-Q(30,n)
            b=1-eta**2*Q(comb(m,16),comb(n,16))
            assert b>0 and gap>0
            c=min(c,up((16*n-240-n*gap*b)/d))
        u.append(c)
    for n in range(m-1,0,-1):u[n]=min(u[n],u[n+1])
    v=slopes(u)
    assert len(v)==m and v[-1]>=0 and all(sum(v[:j])>=u[j] for j in range(1,m+1))
    assert all(x>=y for x,y in zip(v,v[1:]))
    value=sum(x*x for x in v)
    assert value<1
    return ceil(10**9*value)


if __name__=='__main__':
    for h,g in [(835,550),(895,410),(940,300)]:print(h,g,bound(h,g))
