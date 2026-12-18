"""Replay the extended 28-fermion interval in the transfer bases of all28."""
from pathlib import Path
import gzip
import json
import replaytwelve28 as T
import replaydiag28 as D


def cover(points):
    assert len(points)==139 and sorted(points)==list(range(177,316))


def replay(r,record):
    if r==7:
        m,e0,v,w,d,piv,Y=record
        A=D
        rank=46
    else:
        assert r==6
        last,m,e0,v,w,d,piv,Y=record
        assert type(last) is int and last==6
        A=T
        rank=94
    assert 176<m<316 and e0==45
    assert d>0 and all(type(t) is int for t in [m,e0,*Y,d,*piv])
    assert len(piv)==(rank+(3 if m<188 else 1) if r==7 else rank) and set(piv)<=set(range(len(Y)))
    assert all(i<j for i,j in zip(piv,piv[1:]))
    Y=[x*d for x in Y]
    for i in piv:Y[i]//=d
    A.validate(m,v,w)
    caps=[A.R(x,y) for x,y in w]
    edge=A.R(e0,10)
    A.excess(m,caps[2],edge)
    total={}
    count=pos=0
    for dim,rows in A.alternate(m,edge,caps,6):
        cs=Y[pos:pos+len(rows)]
        assert len(cs)==len(rows)
        A.test_signs(dim,cs)
        for x,row in zip(cs,rows,strict=True):
            for t,v0 in row.items():total[t]=total.get(t,0)+x*v0
        pos+=len(rows)
        count+=dim
    assert pos==len(Y) and len(total)==rank and not any(total.values())
    return pos,count,len(total)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    import sys
    for r in ([int(sys.argv[1])] if len(sys.argv)>1 else [6,7]):
        assert r in (6,7)
        points=[]
        totals=[0]*3
        with gzip.open(Path(__file__).with_name(f'range28-{r}.jsonl.gz'),'rt') as f:
            for line in f:
                z=json.loads(line)
                points.append(z[7-r])
                totals=[a+b for a,b in zip(totals,replay(r,z),strict=True)]
        cover(points)
        print(r,len(points),'identities in transfer coordinates:',totals)
