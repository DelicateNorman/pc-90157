"""Polynomial and spectral verification for the middle cut of 24 fermions."""
from math import comb
from fractions import Fraction as F
from pathlib import Path
import gzip
import json
import verifymiddle66 as V
from verifymiddle66 import K, P, R, m


def system():
    rows,sizes=V.system(K(33,10))
    rows[-1]=rows[-1]+(V.Row({(0,0,1):K(1)})-V.one*K(72,m))*1280
    return V.clear(rows),sizes


def signs(polys,sizes):
    start=3
    count=0
    for n in sizes:
        end=start+n*(n+1)//2
        block=polys[start:end]
        degrees=[block[(i+1)*(i+2)//2-1].degree() for i in range(n)]
        assert min(degrees)>=0
        D=max(degrees)
        shifts=[D-h for h in degrees]
        a=[]
        for i in range(n):
            for j in range(i+1):
                v=block[i*(i+1)//2+j]
                power=shifts[i]+shifts[j]
                assert power%2==0 or not v
                b=v*P([0,1])**(power//2)
                assert b.degree()<=D
                a.append(b(P([30000,1])))
        for h in range(D+1):
            V.positive([[a[max(i,j)*(max(i,j)+1)//2+min(i,j)][h]
                         for j in range(n)] for i in range(n)])
            count+=1
        start=end
    assert start==len(polys)
    return count


def verify(data,rows,sizes):
    assert all(type(x)==int for p in data for x in p)
    polys=[P(u) for u in data]
    total={}
    for row,c in zip(rows,polys,strict=True):
        for i,v in row.items():total[i]=total.get(i,P())+v*c
    assert len(total)==33 and not any(total.values())
    assert len(polys)==116 and max(x.degree() for x in polys)<=72
    return signs(polys,sizes)


def spectral(s):
    assert 2<=s<=83
    x=F(33,10)
    e=F(5*s,46)
    bound=[F(0)]*13
    for t in range(11,0,-1):
        bound[t]=1+bound[t+1]+(23-2*t)*e/t
    B=F(23)/x*F(10+43*(s-1),1000)
    r=F(2399,200)+(s-1)*x
    A=F(1)
    for t in range(1,13):
        assert r>0
        A*=r
        B*=bound[t]
        r-=1+B/(A*t)
        r=F((r*10000)//1,10000)
    assert r>0
    return r


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    assert F(41,10)**2*F(8,10)<320*F(43,1000)
    assert F(288,30000)<F(1,100)
    assert F(12*29989,30000)>F(2399,200)
    print('minimum last lower bound, multiplicity',min((spectral(s),s) for s in range(2,84)))
    with gzip.open(Path(__file__).with_name('exact66.json.gz'),'rt') as f:data=json.load(f)
    rows,sizes=system()
    print('116 multipliers; 33 identities;',verify(data,rows,sizes),'positive coefficient matrices')
