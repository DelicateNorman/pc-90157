"""Raw trace proof for half-degrees (7,9,24). Assertions required."""
import gzip,json
from pathlib import Path
from fractions import Fraction as K
from verifyunequal32 import parameters,spectral,system,pd
from covarbound32 import local,counts,profile as budget,eta,delta
from shortpower32 import sine,KERNEL,expand,certificate


def verify():
    sine(KERNEL)
    assert K(16*24,40)<K(13,4)**2
    poly=expand(KERNEL,40)
    n,low=certificate(poly)
    assert n==135751 and low>306000000
    from math import comb
    a,b,c,d=[K(comb(16,j),comb(40,j)) for j in range(1,5)]
    v=a-7*b+12*c-6*d
    assert v<0 and 3*(b-2*c+d)+v/40<K(43,25)**2*(a-b)**2
    U=(eta+K(1,5000))**2/K(153,500)
    turn=eta-25*U/86
    assert 0<turn<eta
    for x in (0,turn,eta):
        assert eta**2-x*x+K(5,6)*(1-K(11,10)*x*x-U-min(U,K(86,25)*(eta-x)))>delta
    print('marked',len(poly),n,low,'direction',local())


def records():
    with gzip.open(Path(__file__).with_name('covar32.jsonl.gz'),'rt') as f:
        return [json.loads(line) for line in f]


def cover(data):
    assert [row[:3] for row in data]==[[7,40,b] for b in 'PQRSTUV']
    assert data[-1][5]==0 and all(u[5]>v[5] for u,v in zip(data,data[1:]))
    return [None]+[K(u[5],1000) for u in data[:-1]]


def check(rec,g):
    r,m,b,h,e,a,t,v,w,d,piv,Y=rec
    assert r==7 and m==40 and v[-1]==254000000
    assert all(type(z) is int for z in (r,m,h,e,a,t,d,*piv,*Y)) and d>0 and min(a,h,t)>=0
    assert (b=='P')==(g is None)
    assert piv==sorted(set(piv)) and 0<=min(piv) and max(piv)<len(Y)
    caps,_=parameters(r,16-r,m-16,v,w)
    profile=tests=cells=0
    assert (h==0)==(g is None)
    if h:
        caps[2]=10-K(h,1600)
        profile=budget(caps[2],g)
    z=caps[2]
    x=K(e,100)
    assert 1<x<z<=K(16*(m-15),m)
    if g is None:spectral(m,x,z)
    else:tests,cells=counts(z,x,g)

    fee=K(t,10000)
    p=K(240,m*(m-1))
    u=K(max(16,m-16),m)**2
    if g is not None:u=min(u,g/(8*(x-1)))
    c=K(33,50)
    assert z>x>p and c<m-15
    assert (z-p)**2+2*c*(z-p)*(K(16,m)-z/(m-15))+c*c*u<=(z-p+c*fee)**2
    y=[v if i in piv else d*v for i,v in enumerate(Y)]
    rows,sizes=system(r,m,x,caps,fee,K(a,1000))
    assert len(y)==len(rows)
    pd(y,sizes)
    val={}
    for row,c in zip(rows,y,strict=True):
        for i,z in row.items():val[i]=val.get(i,0)+z*c
    assert len(val)==len(piv) and not any(val.values())
    return len(rows),len(sizes),sum(sizes),len(val),tests,cells,profile


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    data=records()
    upper=cover(data)
    verify()
    stats=[]
    for row,g in zip(data,upper,strict=True):
        item=check(row,g)
        print(*row[:3],*item)
        stats.append(item[:-1])
    print('records and totals',len(data),list(map(sum,zip(*stats))))
