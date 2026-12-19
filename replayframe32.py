"""Different overlap multipliers, bisection on occupations and full transfer replay."""
from pathlib import Path
from math import ceil
from fractions import Fraction as F
import gzip,json
from replaysame32 import R,Sum,blocks,test_signs,excess,validate
from replayorbitalbound32 import occupation,upper


def independent(m):
    s=R(8,m-8)
    p=R(56,(m-8)*(m-9))
    q=R((m-16)*(m-17),240)
    x=R(7,10)
    y=R(2,5)
    for a,b,c in [(R(67,100),R(97,100),R(1)),(R(44,100),R(99,100),R(11,5))]:
        assert c>a>c*s and b*(a+c*s)>1-s
        assert b*(a-c*p)>2*p*q
        def P(u,v):return a*(1-u*u)+b*(1-v*v)/2+c*(u*u-v)-2*u*(1-v)
        if c==1:
            # Convex in u. At u=x maximize over all v, at u=1 use b<1.
            assert P(x,(2*x-1)/b)<0 and b<1
            assert 2*x>1
        else:
            # Convex in u on [0,x]; decreasing in v above y.
            assert c>2*x and P(0,y)<0 and P(x,y)<0


def square(H):
    m=52
    C=[i-F(i*(i-1),m) for i in range(17)]
    v=C[16]-F(H,m*m)
    A=(C[16]-F(21,25))*m/v
    R0=F(1,4)/(v-1)
    q=[None]*17
    b=[None]*17
    for i in reversed(range(1,17)):
        assert C[i]>=v>C[i-1]
        b[i]=v
        q[i]=1-occupation(m,i,v,A)
        v+=1-2*q[i]
    a=F(0)
    for i in range(2,17):
        c=C[i]/q[i]**2
        d=C[i-1]/q[i-1]**2
        terms=[i-b[i]/q[i],c*R0*(i-1-b[i-1]/q[i-1]),
               c*d*R0**2*(b[i-1]+C[i-2]*a)/b[i-1]]
        a=sum(map(upper,terms))**2
    return a


def limits(r,m,e,label,v,w):
    assert m in (52,53) and 4<=r<=8
    assert len(w)==6 and all(type(t)==int and t>0 for pair in w for t in pair)
    assert len(v)==4 and all(type(t)==int for t in v)
    caps=[R(x,y) for x,y in w]
    if r!=8:
        assert label=='-' and e==49
        validate(r,m,v,w)
    else:
        independent(m)
        assert v[0]==0 and [R(i,10**9) for i in v[1:]]==[R(7,10),R(7,10),R(2,5)]
        for i,k in enumerate((8,8,m-16,m-8,m-8,16)):
            n=m-k
            tt=R(v[i%3+1],10**9)
            d=caps[i]
            assert 1<d<R((k+1)*n,m)
            S=((k+1)*n-m+m*tt*tt)/d
            J=k*(1-d/(k+1))
            L=R(n,n-1)*(n-d)
            left=(S*k*k>=4*(k+1)**2*J and J*S<k*k)
            right=(S>=4*L and L*S<n*n)
            assert left or right or 1+S*R(k,4*(k+1))<=d
        if m==53:assert label=='-' and e==50
        else:
            assert label in ('A','B','C')
            i=['A','B','C'].index(label)
            assert e==(21,35,50)[i]
            ds=[caps[2]]+[16-R(240*52+h,52**2) for h in (730,780)]
            assert ds[0]>ds[1]>ds[2]>5
            caps[2]=ds[i]
            if i<2:assert square([730,780][i])<F(e,10)<ds[i+1]
    if e>=49:excess(m,caps[2],R(e,10))
    return caps


def replay(record):
    label,r,m,e,v,w,d,piv,Y=record
    assert d>0 and all(type(t) is int for t in [m,r,e,*Y,d,*piv])
    assert len(piv)==100+2*r and set(piv)<=set(range(len(Y))) and min(piv)==3 and 4 in piv
    assert all(i<j for i,j in zip(piv,piv[1:]))
    Y=[x*d for x in Y]
    for i in piv:Y[i]//=d
    caps=limits(r,m,e,label,v,w)
    edge=R(e,10)
    total=Sum()
    count=pos=nb=0
    for dim,rows in blocks(r,m,edge,caps):
        cs=Y[pos:pos+len(rows)]
        assert len(cs)==len(rows)
        test_signs(dim,cs)
        for x,row in zip(cs,rows,strict=True):
            for t,v0 in row.items():total[t]=total.get(t,0)+x*v0
        pos+=len(rows)
        count+=dim
        nb+=bool(dim)
    assert pos==len(Y) and len(total)==len(piv)
    assert not any(total.values())
    return pos,nb,count,len(total)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    with gzip.open(Path(__file__).with_name('frame32.jsonl.gz'),'rt') as f:
        data=[json.loads(s) for s in f]
    expected={('-',i,j) for i in range(4,9) for j in (52,53) if (i,j)!=(8,52)}
    expected|={(b,8,52) for b in 'ABC'}
    assert len(data)==12 and {tuple(z[:3]) for z in data}==expected
    for h in (730,780):print('gap',h,ceil(square(h)*10**8))
    stats=[]
    for rec in data:
        stats.append(replay(rec))
        print(*rec[:4],*stats[-1])
    print('transfer records, multipliers, positive blocks, pivots, coordinates',len(data),[sum(a) for a in zip(*stats)])
