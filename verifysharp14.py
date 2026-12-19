"""Raw proof of the 14/18 comparison at 56, 58, 76 and 78 orbitals."""
from fractions import Fraction as K
from math import prod
from pathlib import Path
from functools import cache
import json,gzip
from verifyunequal32 import system,pd,C,cap
from shortnest import params,price
from excess14 import counts,shifted,direct
from profile14 import test
from sign14 import slices,overlap


def parameters(r,k,l,v,w):
    j=(r,k,l)
    m=sum(j)
    assert len(v)==4 and all(type(x) is int for x in v)
    s,*etas=[K(x,10**9) for x in v]
    o=[K(q,m-q) for q in j]
    p=[C(q,2)/C(m-q,2) for q in j]
    assert K(1,2)<s<1 and s*s-s+2*prod(o)>0
    assert s*s>p[0]*p[1] and s**3>s*sum(p[i]*p[i-1] for i in range(3))+2*prod(p)
    y=3*s/(2-s)
    assert etas[2]==K(params[m][0],1000)
    overlap(m,s)
    for i,e in enumerate(etas[:2]):
        z=(y-e)**2
        assert 0<e<min(1,y) and z<4*e and (4*e-z)**2>o[i-1]*o[i-2]*(4-z)**2
    assert len(w)==6 and all(type(h) is int and h>0 for pair in w for h in pair)
    d=[K(x,y) for x,y in w]
    checks=[cap(m,q,e,h) for q,e,h in zip((*j,*(m-x for x in j)),etas*2,d,strict=True)]
    return d,checks



def records():
    with gzip.open(Path(__file__).with_name("sharp14.jsonl.gz"),"rt") as f:
        return [json.loads(s) for s in f]


def cover(data):
    assert [r[0] for r in data]==[28]*9+[29]*7+[38]*8+[39]*6
    previous=0
    for i,row in enumerate(data):
        m,z,h,e,a=row[:5]
        assert z==previous and (z==0)==(h==0)==(i==0 or m!=data[i-1][0])
        assert (not z or 0<=a<z)
        previous=a
    assert previous==0


@cache
def tables():
    L,P=[json.loads(Path(__file__).with_name(f).read_text()) for f in ('shortprices.json','shortnest.json')]
    assert all(type(v) is int for row in L+P for v in row)
    return L,P


@cache
def estimates(m,z,h,e,t):
    g=K(z,1000)
    d=16-K(240*m+h,m*m)
    x=K(e,100)
    n=shifted(m,d,x,g,K(t,10000))
    return (*counts(m,d,x,g),test(m,d,g,*tables()),int(n==2))


def verify(rec):
    m,z,h,e,a,t,v,w,d,piv,Y=rec
    assert m in params and min(a,h,t,z)>=0 and d>0 and t>0
    assert all(type(x) is int for x in (m,z,h,e,a,t,d,*piv,*Y))
    assert piv==sorted(set(piv)) and 0<=min(piv) and max(piv)<len(Y)
    caps,_=parameters(7,9,m-16,v,w)
    x=K(e,100)
    fee=K(t,10000)
    if h:
        caps[2]=16-K(240*m+h,m*m)
        stats=estimates(m,z,h,e,t)
    else:
        direct(m,caps[2],x,fee)
        stats=(0,0,0,0)
    y=[v if i in piv else d*v for i,v in enumerate(Y)]
    rows,sizes=system(7,m,x,caps,fee,K(a,1000))
    assert len(y)==len(rows)
    pd(y,sizes)
    val={}
    for row,c in zip(rows,y,strict=True):
        for i,z in row.items():val[i]=val.get(i,0)+z*c
    assert len(val)==len(piv) and not any(val.values())
    return len(rows),len(sizes),sum(sizes),len(val),*stats


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    data=records()
    cover(data)
    slices()
    L,P=tables()
    print('prices',len(L),len(P),*map(sum,zip(*map(price,P))))
    results=[]
    for row in data:
        results.append(verify(row))
        print(*row[:6],*results[-1])
    print('raw totals',len(data),list(map(sum,zip(*results))))
