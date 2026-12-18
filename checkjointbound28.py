"""Check the simultaneous comparison on paired and decomposable examples."""
from decimal import Decimal as D, localcontext
from fractions import Fraction as R
from math import prod, comb as C
from pathlib import Path
import gzip
import json
import verifyjointbound28 as V
import replayjointbound28 as A


def gaps(r,k,l,u,w):
    m=k+l+r
    sigma,*values=[D(v)/10**9 for v in u]
    ks=(r,k,l)
    odds=[D(i)/(m-i) for i in ks]
    g=[D(C(i,2))/C(m-i,2) for i in ks]
    yield sigma-(1+(1-8*prod(odds)).sqrt())/2
    a=sum(g[i]*g[i-1] for i in range(3))
    b=2*prod(g)
    x=1+a+b
    for _ in range(40):
        x-=(x**3-a*x-b)/(3*x*x-a)
    assert abs(x**3-a*x-b)<D('1e-63')
    yield sigma-x
    for i,q in enumerate(ks):
        eta=values[i]
        rho=(odds[i-1]*odds[i-2]).sqrt()
        yield eta+2*((eta-rho)/(1-rho)).sqrt()-3*sigma/(2-sigma)
        for j,Q in ((i,q),(i+3,m-q)):
            n=m-Q
            d=D(w[j][0])/w[j][1]
            L=(((Q+1)*n-m*(1-eta**2))/d).sqrt()
            assert 1<d<D((Q+1)*n)/m
            # Maximize both parabolas, including endpoints (no branch flags).
            x=min((Q*(1-d/(Q+1))).sqrt(),L*Q/(2*(Q+1)))
            y=min((n*(n-d)/(n-1)).sqrt(),L/2)
            yield d-min(1+L*x-(1+1/D(Q))*x*x,L*y-y*y+(n-d)/(n-1))


def reject(fn,*args):
    try:fn(*args)
    except AssertionError:return 1
    raise AssertionError('accepted a corruption')


def trial(r,m,edge):
    q=(r,14-r,m-14)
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
    caps=[R((r+1)*(m-r),m) for r in (*q,*(m-u for u in q))]
    rows,sizes=V.system(r,m,R(edge,10),caps,0)
    x={k:coord(k) for k in set().union(*rows)}
    res=[sum(x[k]*a for k,a in row.items()) for row in rows]
    off=5
    assert res[:off+2]==[0]*(off+1)+[1]
    for n in sizes:
        M=[[R(0)]*n for _ in range(n)]
        for i in range(n):
            for j in range(i+1):
                M[i][j]=M[j][i]=res[off]/(1+(i!=j))
                off+=1
        for i in range(n):
            p=M[i][i]
            assert p>=0
            if not p:assert not any(M[i][i:])
            else:
                for j in range(i+1,n):
                    for k in range(i+1,n):
                        M[j][k]-=M[j][i]*M[i][k]/p
    assert off==len(rows)
    return len(rows)

def moves(r,m,e,caps):
    # Disjoint determinants in the three positions. These test the
    # coefficients, not feasibility at the threshold.
    j=(r,14-r,m-14)
    b=[2*q for q in j]
    rows,sizes=V.system(r,m,R(e,10),caps,500)
    def val(key):
        if not key:return 1
        i,k,h=key
        return C(b[i],h) if i==k else 0
    def evalrow(pos):return sum(v*val(key) for key,v in rows[pos].items())
    def ratio(u,a,d):
        x,y,z=sorted(q+d*((i==a)-(i==u)) for i,q in enumerate(j))
        c=R(C(j[u],d)*C(m-j[u]+d,d),C(j[a]+d,d)*C(m-j[a],d))
        assert c==R(C(x+y,x)*C(x+z,x)*C(m,r),C(m,x)*C(14,r)*C(m-j[1],r))
        if x+y==14 and 4<=x<=7:return c
        if (x,y)==(6,7) and m>500:return c*R(1002,1005)
        assert x<=3 or x+y<13 or x+y==13 and (x<=5 or m<=500)
        return c*R(200,201)
    pos=7+2*(b[0]*2+b[1]+3)
    start=pos
    for u,a in ((0,1),(0,2),(1,0),(1,2)):
        for d in (2,3):
            for i in range(3):
                right=ratio(u,a,d)*(i!=a)-(i==u)
                assert evalrow(pos)==C(b[i],2*d)*right
                pos+=1
    count=0
    for a,idx in enumerate(i for i,t in enumerate(sizes) if t==8):
        idx+=6
        for u in range(2):
            if u==a:continue
            assert sizes[idx]==6
            q=5+sum(v*(v+1)//2 for v in sizes[:idx])
            assert evalrow(q)==ratio(u,a,1)*C(2*m-b[a],2)-C(b[u],2)
            idx+=1
            count+=1
    assert count==4 and pos-start==24
    return count+pos-start


def stress(rec):
    r,m,e,delta,v,w,d,piv,Y=rec
    bad=[rec[:-1]+[Y[:-1]],rec[:-2]+[piv[::-1],Y],rec[:-3]+[d+1,piv,Y]]
    for i in (0,3,5,6,7,30,60,80,87,94,101,120,135,140,150,173,200,398,600,-1):
        z=Y[:]
        z[i]+=1
        bad.append(rec[:-1]+[z])
    bad.extend([rec[:2]+[e-1]+rec[3:],rec[:2]+[e+1]+rec[3:],rec[:3]+[delta+1]+rec[4:]])
    return sum(reject(fn,b) for fn in [V.check,A.replay] for b in bad)


def main():
    total=corrupt=tests=paired=0
    least=1
    points=[]
    with gzip.open(Path(__file__).with_name('jointbound28.jsonl.gz'),'rt') as f:
        for line in f:
            z=json.loads(line)
            r,m,e,delta,v,w=z[:6]
            k=14-r
            points.append((r,m))
            caps=V.parameters(r,k,m-14,v,w)[0]
            total+=moves(r,m,e,caps)
            paired+=trial(r,m,e)
            if m in (350,6000):corrupt+=stress(z)
            for i in range(10):
                u=v[:]
                y=w[:]
                if i<4:u[i]=1
                else:y[i-4]=[100001,100000]
                corrupt+=reject(V.parameters,r,k,m-14,u,y)
                corrupt+=reject(A.validate,r,m,u,y)
            with localcontext() as ctx:
                ctx.prec=90
                for gap in gaps(r,k,m-14,v,w):
                    assert gap>0
                    tests+=1
                    least=min(least,gap)
    for fn in (V.coverage,A.cover):
        fn(points)
        for i in range(len(points)):
            corrupt+=reject(fn,points[:i]+points[i+1:])
            corrupt+=reject(fn,points[:i]+[points[i-1]]+points[i+1:])
    print(total,'comparisons;',tests,'decimal checks; minimum',least)
    print(corrupt,'rejections;',paired,'paired entries')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    main()
