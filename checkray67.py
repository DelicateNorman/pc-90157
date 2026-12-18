"""Independent arithmetic, paired test, corruptions and the cap boundary."""
from fractions import Fraction as R
from math import comb as C,prod
from decimal import Decimal as D,localcontext
from pathlib import Path
import gzip
import json
import verifyray67 as V
import replayray67 as W


def trial(m,rows,sizes,ordinary):
    q=(6,7,m-13)
    # Paired split spectrum, primitive degree u=h-2t with t full pairs.
    def eig(r,k,t):
        u=k-2*t
        if r<u+t or m-r<t:return R(0)
        return R(C(m-u,r-u-t)*C(m-r+t,t)**2,C(m-u,t)*C(m,r))
    def dim(u):return C(2*m,u)-(C(2*m,u-2) if u>1 else 0)
    def mixed(i,j,k):
        for a in (i,j):
            assert sum(dim(k-2*t)*eig(q[a],k,t) for t in range(k//2+1))==C(2*q[a],k)
        return sum(dim(k-2*t)*eig(q[i],k,t)*eig(q[j],k,t) for t in range(k//2+1))
    def cub(i,t):
        return eig(q[i-1],2,t) if i<4 else R(q[i-4],m)
    def coord(key):
        if not key:return R(1)
        if len(key)==3:return mixed(*key)
        return sum(dim(2-2*t)*prod(cub(i,t) for i in key[1:]) for t in (0,1))

    def eval0(p):return R(int(p.a(m)),int(p.b(m)))
    x={k:coord(k) for k in set().union(*rows)}
    values=[sum(eval0(a)*x[k] for k,a in row.items()) for row in rows]
    assert values[:44]==[0]*44 and values[44]==1
    d=R(13*(m-12),m)
    p=R(156,m*(m-1))
    edge=R(22,5)
    g=lambda z:(z-p)**2*(z-edge)
    if not ordinary:
        assert values[96]<0 and values[-1]==g(d-R(400,m*m))-g(d)<0
        return len(values)
    assert values[-1]==0
    off=5
    for n in sizes:
        M=[[R(0)]*n for _ in range(n)]
        for i in range(n):
            for j in range(i+1):
                M[i][j]=M[j][i]=values[off]/(1+(i!=j))
                off+=1
        for i in range(n):
            a=M[i][i]
            assert a>=0
            if not a:assert not any(M[i][i:])
            else:
                for j in range(i+1,n):
                    for k in range(i+1,n):
                        M[j][k]-=M[j][i]*M[i][k]/a
    assert len(values)==off==236
    return off


def checkcap(m):
    # Direct characteristic polynomial and unsquared inequalities.
    with localcontext() as ctx:
        ctx.prec=110
        s=1-D(63)/(10*m)
        a=1-D(18)/m
        j=(6,7,m-13)
        o=[D(q)/(m-q) for q in j]
        p=[D(C(q,2))/C(m-q,2) for q in j]
        assert s>(1+(1-8*prod(o)).sqrt())/2
        A=sum(x*p[i-1] for i,x in enumerate(p))
        B=2*prod(p)
        root=D(2)
        for _ in range(32):root-=(root**3-A*root-B)/(3*root**2-A)
        assert abs(root**3-A*root-B)<D('1e-92') and root<s
        v=(o[0]*o[1]).sqrt()
        assert a+2*((a-v)/(1-v)).sqrt()>3*s/(2-s)
        c=D(13)*(m-12)/m
        d=c-D(400)/m**2
        L=(m*(c-1+a*a)/d).sqrt()
        t=min((13*(13-d)/12).sqrt(),L/2)
        assert L*t-t*t+(13-d)/12<d
    W.excess(m,W.R(13*(m-12)*m-400,m*m),W.R(22,5))
    return 4,72


def reject(fn,*args):
    try:fn(*args)
    except AssertionError:return 1
    raise AssertionError('accepted a corrupted test')


def controls(rows,sizes,data):
    y=list(map(V.P,data))
    neg=[-p for p in y]
    V.identity(rows,neg)
    count=reject(V.signs,neg,sizes)
    count+=reject(W.coefficients,[[-z for z in p] for p in data])
    count+=reject(V.identity,rows,y[:-1])
    count+=reject(W.node,1500,data[:-2]+[[0],data[-1]])
    for i in (0,3,4,5,6,19,44,45,52,53,57,66,71,78,82,84,90,
              95,97,100,104,121,147,150,187,205,234,235):
        u=data.copy()
        u[i]=[1+int((u[i] or [0])[0]),*u[i][1:]]
        count+=reject(V.identity,rows,list(map(V.P,u)))
        count+=reject(W.node,1500,u)
    assert count==60
    return count


def main():
    pts=(1500,1501,1650,1799,23000,85000,10**6,10**10)
    decimal=excess=0
    for m in pts:
        a,b=checkcap(m)
        decimal+=a
        excess+=b
    print(decimal,'decimal checks;',excess,'spectral counts')
    inputs=(1500,1501,6000,23000,85000)
    with gzip.open(Path(__file__).with_name('ray67.json.gz'),'rt') as f:y=json.load(f)
    for ordinary in (False,True):
        rows,sizes=V.system(ordinary)
        print(sum(trial(m,rows,sizes,ordinary) for m in inputs),
              'paired entries; ordinary caps',ordinary)
        if not ordinary:print(controls(V.clear(rows),sizes,y),'corruptions rejected')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    main()
