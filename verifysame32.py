"""Integer identities on 108 and 110 orbitals. Use assertions."""
import gzip
import json
from pathlib import Path
from verifycut32 import K, Row, one, parameters, system as earlier, pd


def system(r,m,edge,caps):
    rows,sizes=earlier(r,m,edge,caps)
    if r==8:
        rows.insert(7,Row({(0,1,16):K(1)})-one)
        sizes.insert(2,1)
    return rows,sizes


def check(record):
    r,m,e,v,w,d,piv,Y=record
    assert r in range(4,9) and m in (54,55) and e==49
    assert all(type(t) is int for t in [r,m,e,d,*piv,*Y]) and d>0
    assert piv==sorted(set(piv)) and 0<=min(piv) and max(piv)<len(Y)
    assert len(piv)==100+2*r and piv[:2]==[3,4]
    y=[x if i in piv else x*d for i,x in enumerate(Y)]
    caps,_=parameters(r,16-r,m-16,v,w)
    rows,sizes=system(r,m,K(e,10),caps)
    assert len(y)==len(rows)==783+6*r
    pd(y,sizes)
    total={}
    for row,c in zip(rows,y,strict=True):
        for key,a in row.items():total[key]=total.get(key,0)+a*c
    assert not any(total.values()) and len(total)==len(piv)
    return len(rows),len(sizes),sum(sizes),len(total)


def records():
    with gzip.open(Path(__file__).with_name("same32.jsonl.gz"),"rt") as f:
        return [json.loads(s) for s in f]


def cover(data):
    assert [row[:2] for row in data]==[[r,m] for m in (54,55) for r in range(4,9)]


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    data=records()
    cover(data)
    stats=[]
    for record in data:
        stats.append(check(record))
        print(*record[:3],*stats[-1])
    print('records, multipliers, positive blocks, pivots, coordinates',len(data),[sum(a) for a in zip(*stats)])
