"""Transfer coordinates, independently checking all four dimensions."""
from pathlib import Path
from math import prod,comb as C
from functools import cache
from fractions import Fraction as Q
from replayunequal32 import R,Sum,test_signs,excess,alternate
from replayprofile14 import profiles,gram,K,input_data
from replayexcess14 import shift,spectrum
from replaysign14 import powers,signs
import json,gzip

def validate(r0,m,v,w):
    s,*eta=map(lambda t:R(t,10**9),v)
    j=[r0,16-r0,m-16]
    o=[R(q,m-q) for q in j]
    z=[R(q*(q-1),(m-q)*(m-q-1)) for q in j]
    assert R(1,2)<s<1 and (2*s-1)**2>1-8*prod(o)
    assert s*s>z[0]*z[1]
    assert s*(s*s-z[0]*z[1])>z[2]*(s*(z[0]+z[1])+2*z[0]*z[1])
    for i,q in enumerate(j):
        a=eta[i]
        p=(3*s-(2-s)*a)
        u=4*(2-s)**2
        if i==2:assert signs(m,r0,s,a)
        else:
            assert 0<a<1 and p>0 and a*u>p*p
            assert ((a*u-p*p)/(u-p*p))**2>o[i-1]*o[i-2]
        for b,h in ((q,i),(m-q,i+3)):
            n=m-b
            d=R(*w[h])
            assert 1<d<=R((b+1)*n,m)
            if d==R((b+1)*n,m):continue
            slope=((b+1)*n-m+m*a*a)/d
            # Maximize each occupation parabola on its own interval, by cases.
            x2=b*(1-d/R(b+1))
            y2=R(n,n-1)*(n-d)
            removal=(slope>=4*y2 and slope*y2<n*n)
            if 4*(b+1)**2*x2<=slope*b*b:
                creation=slope*x2<b*b
            else:
                creation=1+slope*R(b,4*(b+1))<=d
            assert removal or creation



@cache
def conditions(m,z,h,e,t,d):
    y=Q(int(d.numerator),int(d.denominator))
    x=Q(e,100)
    g=Q(z,1000)
    assert 3<=x<y<=Q(16*(m-15),m)
    n=shift(m,y,x,g,Q(t,10000))
    if not z:
        excess(m,d,R(e,100))
        return (0,0,0,0)
    return (*spectrum(m,y,x,g),profiles(m,y,g),n)


def replay(record):
    r=7
    m,z,h,e,lower,t,v,w,d,piv,Y=record
    assert m in K and v[-1]==10**6*K[m] and t>0
    assert d>0 and all(type(u) is int for u in [m,r,h,e,lower,t,*v,*Y,d,*piv])
    assert min(h,t,lower)>=0 and len(w)==6 and len(v)==4
    assert all(type(z) is int and z>0 for pair in w for z in pair)
    assert len(piv)==68+min(m,32)+2*r and set(piv)<=set(range(len(Y)))
    assert all(i<j for i,j in zip(piv,piv[1:]))
    Y=[x*d for x in Y]
    for i in piv:Y[i]//=d
    validate(r,m,v,w)
    caps=[R(x,y) for x,y in w]
    if h:caps[2]=R(16*(m-15)*m-h,m*m)
    stats=conditions(m,z,h,e,t,caps[2])
    edge=R(e,100)
    shift=R(t,10000)
    total=Sum()
    count=pos=blocks=0
    for dim,rows in alternate(r,m,edge,caps,shift,R(lower,1000)):
        cs=Y[pos:pos+len(rows)]
        assert len(cs)==len(rows)
        test_signs(dim,cs)
        for x,row in zip(cs,rows,strict=True):
            for t,v0 in row.items():total[t]=total.get(t,0)+x*v0
        pos+=len(rows)
        count+=dim
        blocks+=dim>0
    assert pos==len(Y) and len(total)==len(piv)
    assert not any(total.values()),(r,m,e,[i for i,v in total.items() if v][:4])
    return pos,blocks,count,len(total),*stats


def cover(data):
    assert {row[0] for row in data}==set(K) and len(data)==30
    prev={}
    for row in data:
        m,g,h,e,a=row[:5]
        assert (g==0)==(m not in prev)==(h==0)
        if g:assert g==prev[m] and g>a>=0
        prev[m]=a
    assert not any(prev.values())


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    with gzip.open(Path(__file__).with_name('sharp14.jsonl.gz'),'rt') as f:
        data=list(map(json.loads,f))
    cover(data)
    powers()
    L,P=input_data()
    print('nested',len(L),len(P),*map(sum,zip(*map(gram,P))))
    results=[]
    for row in data:
        results.append(replay(row))
        print(*row[:6],*results[-1])
    print('transfer totals',len(data),list(map(sum,zip(*results))))
