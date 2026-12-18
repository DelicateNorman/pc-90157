"""Separate exact replay in transfer weights, complementary cubics and reversed pivots."""
import gzip
import json
from pathlib import Path
from r32spec import blocks, test_signs, Z, R, Sum
from replaytail32 import counts


def decode(line,cut,m,case):
    k,b,t,scale,indices,coeff=json.loads(line)
    assert k==cut and t==m and b==case
    assert all(type(a) is int for a in [k,t,scale]) and scale>0
    n=counts[cut][0]
    l=(79,84,87,89,91)[cut-4]
    assert type(indices)==list and type(coeff)==list and len(indices)==l and len(coeff)==n
    assert all(type(a) is int for a in indices+coeff)
    times=[Z(scale)]*n
    used=[False]*n
    for i in indices:
        assert 0<=i<n and not used[i]
        times[i]=Z(1)
        used[i]=True
    assert all(used[:5])
    return [a*b for a,b in zip(coeff,times,strict=True)]


def node(r,m,y,branch,margin=R(1,25),strong=None,edge=None):
    assert (r,branch) in [(4,'plain'),(5,'plain'),(6,'plain'),(7,'plain'),(8,'high'),(8,'low')]
    if strong is None:strong=(r==8)
    if edge is None:edge=R(2) if branch=='low' else R(5)
    total={}
    i=tests=0
    assert len(y)==counts[r][0]
    for size,rows in blocks(r,m,edge=edge,price=0,strong=strong):
        if size:
            assert len(rows)==size*(size+1)//2
            test_signs(size,y[i:i+len(rows)])
            tests+=1
        for row in rows:
            if i==6+2*(16+r) and branch=='high':
                assert row=={():1}
                row=Sum({(2,1):1,():64-2*m-R(512,m)-margin})
            for k,x in row.items():
                if x:total[k]=total.get(k,0)+x*y[i]
            i+=1
    assert (i,len(total))==counts[r]
    assert not any(total.values()),(r,m,[k for k,v in total.items() if v][:3])
    return tests,len(total)


def archive(f,cases):
    for cut,case in cases:
        for m in range(220,351):
            line=f.readline()
            assert line
            yield cut,case,m,decode(line,cut,m,case)
    assert not f.read(1)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    from replaypointmoment32 import test
    print("independent moment test",test())
    total=signs=n=0
    for file,cases in [('point32a.json.gz',[(i,'plain') for i in (4,5,6)]),
                       ('point32b.json.gz',[(7,'plain'),(8,'high'),(8,'low')])]:
        with gzip.open(Path(__file__).with_name(file),'rb') as f:
            for r,b,m,y in archive(f,cases):
                if m==220:checks=ids=0
                a,c=node(r,m,y,b)
                checks+=a
                ids+=c
                signs+=a
                total+=c
                n+=1
                if m==350:print(r,b,checks,ids)
    print('records, positive matrices, transfer checks',n,signs,total)
