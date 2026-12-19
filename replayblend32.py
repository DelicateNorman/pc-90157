"""Independent spectral and transfer-weight tests in 98 orbitals."""
from pathlib import Path
import gzip,json
from replaycut32 import unit
from replaysame32 import R,Sum,blocks,test_signs,excess,validate
from replayblendbound32 import estimate,gram,small
from fractions import Fraction as Q


def limits(r,m,b,v,w):
    assert m==49 and r in range(4,9)
    assert len(w)==6 and all(type(t) is int and t>0 for pair in w for t in pair)
    assert len(v)==4 and all(type(t) is int for t in v)
    caps=[R(x,y) for x,y in w]
    if r<8:
        validate(r,m,v,w)
        if r==7:
            assert b in ('P','Q') and v[3]<=606151630
            if b=='P':return caps,300
            caps[2]=R(26156,2401)
        else:assert b=='-'
        return caps,0
    assert b in list('ABCDEFGHIJ') and v==[0,33,33,17]
    for i,k in enumerate((8,8,33,41,41,16)):
        n=m-k
        tt=R(v[i%3+1],m)
        d=caps[i]
        assert 1<d<R((k+1)*n,m)
        S=((k+1)*n-m+m*tt*tt)/d
        J=k*(1-d/(k+1))
        L=R(n,n-1)*(n-d)
        left=(S*k*k>=4*(k+1)**2*J and J*S<k*k)
        right=(S>=4*L and L*S<n*n)
        assert left or right or 1+S*R(k,4*(k+1))<=d
    t=ord(b)-65
    if t>0:caps[2]=R(26656-[950,1080,1150,1180,1210,1225,1240,1250,1260][t-1],2401)
    return caps,[850,650,520,465,415,370,320,270,200,0][t]


def rows(r,m,e,caps,l):
    yield from blocks(r,m,e,caps)
    if l:
        base=-32**2
        value=unit*(base-R(512,49)-R(l,1000))
        for i in range(2,33,2):
            value+=Sum({(2,i):i-(32-i)**2-base})
        yield 1,[value]


def replay(record):
    label,r,m,e,v,w,d,piv,Y=record
    assert d>0 and all(type(t) is int for t in [m,r,e,*Y,d,*piv])
    assert len(piv)==100+2*r and set(piv)<=set(range(len(Y))) and min(piv)==3 and 4 in piv
    assert all(i<j for i,j in zip(piv,piv[1:]))
    Y=[x*d for x in Y]
    for i in piv:Y[i]//=d
    caps,l=limits(r,m,label,v,w)
    assert e==(49 if r<8 else 50 if label in 'AB' else 51)
    edge=R(e,10)
    excess(m,caps[2],edge)
    total=Sum()
    count=pos=nb=0
    for dim,rr in rows(r,m,edge,caps,l):
        cs=Y[pos:pos+len(rr)]
        assert len(cs)==len(rr)
        test_signs(dim,cs)
        for x,row in zip(cs,rr,strict=True):
            for t,v0 in row.items():total[t]=total.get(t,0)+x*v0
        pos+=len(rr)
        count+=dim
        nb+=bool(dim)
    assert pos==len(Y) and len(total)==len(piv)
    assert not any(total.values())
    return pos,nb,count,len(total)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    with gzip.open(Path(__file__).with_name('blend32.jsonl.gz'),'rt') as f:
        data=[json.loads(s) for s in f]
    ids={('-',r,49) for r in range(4,7)}|{(b,7,49) for b in 'PQ'}|{(b,8,49) for b in 'ABCDEFGHIJ'}
    assert len(data)==15 and {tuple(z[:3]) for z in data}==ids
    small()
    prices=json.loads(Path(__file__).with_name("price49.json").read_text())
    assert len(prices)==19
    print('prices, Gram blocks, pivots',len(prices),*map(sum,zip(*(gram(line) for line in prices))))
    for g,h in ((850,950),(650,1080),(520,1150),(465,1180),(415,1210),
                (370,1225),(320,1240),(270,1250),(200,1260)):
        print('bound',h,g,*estimate(Q(26656-h,2401),g,prices))
    stats=[]
    for rec in data:
        stats.append(replay(rec))
        print(*rec[:4],*stats[-1])
    print('transfer records, multipliers, positive blocks, pivots, coordinates',len(data),[sum(a) for a in zip(*stats)])
