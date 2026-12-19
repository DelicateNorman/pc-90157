"""Transfer coordinates, reverse elimination, closed intervals and mixture vertices."""
import gzip,json
from pathlib import Path
from math import comb as C
from functools import cache
from replayunequal32 import R,excess,alternate,Sum,test_signs,validate
from replayshortpower32 import COEF,approximate,expression,positive
from replaycovarbound32 import boxes,spectrum,estimate


def powers():
    approximate(COEF)
    assert 16*24*16<169*40
    p=expression(COEF,40)
    p[()]-=R(15,2000)
    nodes=positive(p)
    assert nodes==135751
    print('Newton',len(p),nodes,'boxes',boxes())
    # The equal groups of 20 attain the largest fourth moment by validate().
    def M(k):
        return R(sum(C(20,j)*C(20,16-j)*(2*j-16)**k for j in range(17)),C(40,16))
    assert 625*M(4)<1849*M(2)**2
    a=R(127,500)
    u=R(1271,5000)**2*500/153
    cut=u*25/86
    assert 0<cut<a
    for t in (0,cut,a):
        z=a-t
        v=min(u,86*t/25 if t else 0)
        assert 1-z*z-u-v-z*z/10>R(6,5)*(R(237,500)+z*z-a*a)


@cache
def bound(d,g):
    return estimate(d,g)


def replay(record,upper):
    r,m,b,h,e,lower,t,v,w,d,piv,Y=record
    assert r==7 and m==40 and v[-1]==254000000 and ((h==0)==(b=='P'))
    assert d>0 and all(type(u) is int for u in [m,r,h,e,lower,t,*v,*Y,d,*piv])
    assert min(h,t,lower)>=0 and len(w)==6 and len(v)==4
    assert all(type(z) is int and z>0 for pair in w for z in pair)
    assert len(piv)==68+min(m,32)+2*r and set(piv)<=set(range(len(Y)))
    assert all(i<j for i,j in zip(piv,piv[1:]))
    Y=[x*d for x in Y]
    for i in piv:Y[i]//=d
    validate(r,m,v,w)
    caps=[R(x,y) for x,y in w]
    edge=R(e,100)
    shift=R(t,10000)
    ordinary=R(16*(m-15),m)
    peak=tests=cells=0
    if h:
        assert upper is not None
        caps[2]=ordinary-R(h,m*m)
        peak=bound(caps[2],upper)
    c=caps[2]
    p=R(120,C(m,2))
    assert p<1<edge<c<=ordinary
    if b=='P':
        assert upper is None
        excess(m,c,edge)
        u=max(R(16,m),1-R(16,m))**2
    else:
        assert upper>R(lower,1000)
        tests,cells=spectrum(c,edge,upper)
        u=upper/(8*(edge-1))
    # Stronger check without using the square of the shift.
    assert 2*(c-p)*(shift-(ordinary-c)/(m-15))>=R(33,50)*u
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
    return pos,blocks,count,len(total),tests,cells,peak


def cover(data):
    groups={(7,40)}
    assert {tuple(x[:2]) for x in data}==groups and len(data)==7
    prev={}
    upper=[]
    for r,m,b,_,_,low,*other in data:
        i,value=prev.get((r,m),(0,None))
        assert b=='PQRSTUV'[i] and (value is None or low<value)
        upper.append(None if i==0 else R(value,1000))
        prev[r,m]=(i+1,low)
    assert all(end==0 for i,end in prev.values())
    return upper


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    with gzip.open(Path(__file__).with_name('covar32.jsonl.gz'),'rt') as f:
        data=[json.loads(s) for s in f]
    bounds=cover(data)
    powers()
    stats=[]
    for row,g in zip(data,bounds,strict=True):
        item=replay(row,g)
        print(*row[:3],*item)
        stats.append(item[:-1])
    print('transfer totals',len(data),list(map(sum,zip(*stats))))
