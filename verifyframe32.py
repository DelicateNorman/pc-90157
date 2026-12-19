"""Fixed-frame overlap caps and integer systems at 104 and 106 orbitals."""
from fractions import Fraction as Q
from pathlib import Path
from math import ceil
import gzip,json
from verifytwelve28 import cap,pd
from verifycut32 import parameters
from verifysame32 import system as previous
from orbitalbound32 import up,R


def overlap(m):
    assert m in (52,53)
    s=Q(8,m-8)
    p=Q(56,(m-8)*(m-9))
    q=Q((m-16)*(m-17),240)
    X=(1-s)/(1+s)
    Y=2*X-1
    assert 0<Y<Q(2,5)<X<Q(7,10)
    for c in (Q(1),(1-s)/(2*s)):
        a=1-(1+c)*s
        assert a>=c*s and a+c*s==1-s
        assert a-c*p>2*p*q
        def F(x,y):return a*(1-x*x)+(1-y*y)*Q(1,2)+c*(x*x-y)-2*x*(1-y)
        if c==1:
            # Equality of polynomials of degree at most two in each argument.
            for x in (0,X,1):
                for y in (-1,Y,1):
                    assert F(x,y)==2*(1+s)*(x-1)*(x-X)-Q(1,2)*(y-2*x+1)**2
        else:
            assert c>a and c>2*X and F(0,Y)<0 and F(X,Y)==0
    return X,Y


def bound(H):
    m=52
    assert H in (730,780)
    def C(i):return Q(i*(m+1-i),m)
    z=C(16)-Q(H,m*m)
    r=1/(4*(z-1))
    A=m*(C(16)-1+Q(4,25))/z
    l={16:z}
    t={}
    c={}
    for j in range(16,0,-1):
        b=l[j]
        assert C(j-1)<b<=C(j)
        if j==1:
            p=Q(0)
        else:
            assert b>1
            x=2*(b-1)/(up(A)+up(A-4*j*(b-1)/(j-1)))
            p=Q(int(R*max((b-1)/(m-j),x*x/(j-1))),R)
            l[j-1]=b-1+2*p
        assert 0<=p<1
        c[j]=1/(1-p)
        t[j]=up(j-c[j]*b)
    B=0
    for j in range(2,17):
        ratio=C(j-2)/l[j-1]
        assert 0<=ratio<1
        v=up(r)*t[j-1]+c[j-1]*up(C(j-1))*r*up(1+ratio*B**2)
        B=Q(ceil(R*(t[j]+c[j]*up(C(j))*v)),R)
    return B**2


def system(r,m,x,caps):
    if x>=5 or r<8:return previous(r,m,x,caps)
    # Only the final scalar depends on x, affinely. Use two admissible count cutoffs.
    rows,sizes=previous(r,m,Q(5),caps)
    high,_=previous(r,m,Q(6),caps)
    rows[-1]=rows[-1]+(high[-1]-rows[-1])*(x-5)
    return rows,sizes


def limits(b,r,m,e,v,w):
    if r<8:
        assert b=='-' and e==49
        return parameters(r,16-r,m-16,v,w)[0]
    assert r==8
    overlap(m)
    assert v==[0,700000000,700000000,400000000] and all(type(t) is int for t in v)
    assert len(w)==6 and all(type(x) is int and x>0 for pair in w for x in pair)
    caps=[Q(x,y) for x,y in w]
    for i,j in enumerate((8,8,m-16,m-8,m-8,16)):
        cap(m,j,Q(v[1+i%3],10**9),caps[i])
    if m==53:
        assert b=='-' and e==50
    else:
        assert b in ('A','B','C')
        h,H,t={'A':(0,730,21),'B':(730,780,35),'C':(780,0,50)}[b]
        assert e==t
        d=lambda k:16-Q(240*m+k,m*m)
        assert d(730)<caps[2]<d(0)
        if h:caps[2]=d(h)
        if H:assert bound(H)<Q(e,10)<d(H)<caps[2]
    return caps


def check(record):
    b,r,m,e,v,w,d,piv,Y=record
    assert r in range(4,9) and m in (52,53)
    assert all(type(t) is int for t in [r,m,e,d,*piv,*Y]) and d>0
    assert piv==sorted(set(piv)) and 0<=min(piv) and max(piv)<len(Y)
    assert len(piv)==100+2*r and piv[:2]==[3,4]
    y=[x if i in piv else x*d for i,x in enumerate(Y)]
    caps=limits(b,r,m,e,v,w)
    rows,sizes=system(r,m,Q(e,10),caps)
    assert len(y)==len(rows)==783+6*r
    pd(y,sizes)
    total={}
    for row,c in zip(rows,y,strict=True):
        for key,a in row.items():total[key]=total.get(key,0)+a*c
    assert not any(total.values()) and len(total)==len(piv)
    return len(rows),len(sizes),sum(sizes),len(total)


def records():
    with gzip.open(Path(__file__).with_name("frame32.jsonl.gz"),"rt") as f:
        return [json.loads(s) for s in f]


def cover(data):
    assert [row[:3] for row in data]==[[b,r,m] for m in (52,53) for r in range(4,9)
                                      for b in ('ABC' if m==52 and r==8 else '-')]


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    data=records()
    cover(data)
    stats=[]
    for H in (730,780):print('gap',H,ceil(bound(H)*10**8))
    for record in data:
        stats.append(check(record))
        print(*record[:4],*stats[-1])
    print('records, multipliers, positive blocks, pivots, coordinates',len(data),[sum(a) for a in zip(*stats)])
