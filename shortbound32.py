"""One-budget active projections and rational majorization for unequal cuts."""
from fractions import Fraction as Q
from math import comb,ceil
from outerbound32 import up,direction,slopes
from functools import cache


@cache
def activity(m,b,eta):
    n=m-b
    assert n>=18
    # (projection coefficient, squared lowering factor)
    lines=[(Q(0),0)]
    for w in range(2*b+1):
        t=16-w//2
        if w%2:
            lines.append((Q(0),(t-1)*(n-t+1)))
        else:
            k=t*(n-t+1)
            if w in (0,2,2*b):
                lines.append((Q(comb(n,t),comb(m,16)),k))
                lines.append((Q(0),k-n))
            else:lines.append((Q(0),k))
    candidates={Q(0)}
    for a,x in lines:
        for c,y in lines:
            if c>a and y>x:candidates.add((y-x)/(c-a))
    return min(v*eta**2+max(k-v*p for p,k in lines) for v in candidates)


def bound(m,d,g,eta):
    extra=Q(9,20) if m>40 else Q(0)
    assert m in range(28,37) or m in range(41,46)
    if extra:assert eta==Q(49,200)
    assert d>6 and 0<g<=1
    S=[Q(0)]
    for j in range(1,m):
        P=min(Q(16,j),Q(16,m)+up(g*(m-j)*j/(2*m))/j)
        f=direction(m,d,P) if P<=Q(12,25) else 1/(4*(d-1))
        z=j*up(f)
        if 1<=m-j<=10:z=min(z,up(activity(m,m-j,eta)/d))
        S.append(z)
    S.append(up((16*(m-15)-m*(1+extra-eta**2))/d))
    for i in range(m-1,0,-1):S[i]=min(S[i],S[i+1])
    v=slopes(S)
    assert len(v)==m and v[-1]>=0 and all(x>=y for x,y in zip(v,v[1:]))
    assert all(sum(v[:i])>=S[i] for i in range(1,m+1))
    score=sum(z*z for z in v)
    assert score<1,(m,d,g,float(score))
    return ceil(10**9*score)


def counts(m,d,x,g):
    d,x,g=map(Q,(d,x,g))
    assert 1<x<d<=11
    for s in range(2,int(496/x)+1):
        e=1/(4*(d-1))+(s-1)/(4*(x-1))
        z=Q(32*s,m)+up(2*s*g*(e-Q(s,m)))
        t=d+(s-1)*x
        B=[Q(0)]*17
        b=lambda i:1-Q(2*(i+1),i*(m-15+i))
        for i in range(15,0,-1):B[i]=1+b(i)*B[i+1]+Q(31-2*i,i)*e
        for i in range(1,17):
            assert t>0 and 0<b(i)<1
            z=min((32-2*i)*e,B[i]*z/t)
            w=(t-1-z/i)/b(i)
            t=Q(int(w*10**10),10**10)
            assert 0<t<=w
    return int(496/x)-1
