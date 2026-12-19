"""Independent transfer coordinates and reversed elimination for the two extra dimensions."""
from pathlib import Path
import gzip
import json
from replaycut32 import alternate, R, Sum, test_signs, validate, excess


def blocks(r,m,edge,caps):
    for i,pair in enumerate(alternate(r,m,edge,caps)):
        if i==7 and r==8:
            # The full transfer on two 16-forms has signs (-1)^j.
            yield 1,[Sum({(0,1,j):-2 for j in range(1,16,2)})]
        yield pair


def replay(record):
    r,m,e,v,w,d,piv,Y=record
    assert 4<=r<=8 and 54<=m<=55 and e==49
    assert d>0 and all(type(t) is int for t in [m,r,e,*Y,d,*piv])
    assert len(piv)==100+2*r and set(piv)<=set(range(len(Y))) and min(piv)==3 and 4 in piv
    assert all(i<j for i,j in zip(piv,piv[1:]))
    Y=[x*d for x in Y]
    for i in piv:Y[i]//=d
    validate(r,m,v,w)
    caps=[R(x,y) for x,y in w]
    edge=R(e,10)
    excess(m,caps[2],edge)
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
    with gzip.open(Path(__file__).with_name('same32.jsonl.gz'),'rt') as f:
        data=[json.loads(s) for s in f]
    assert len(data)==10
    assert {(row[0],row[1]) for row in data}=={(i,j) for i in range(4,9) for j in range(54,56)}
    stats=[]
    for rec in data:
        stats.append(replay(rec))
        print(*rec[:3],*stats[-1])
    print('transfer records, multipliers, positive blocks, pivots, coordinates',len(data),[sum(a) for a in zip(*stats)])
