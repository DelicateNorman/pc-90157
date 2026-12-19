"""Separate exact replay in transfer weights, complementary cubics and reversed pivots."""
import gzip
import json
from pathlib import Path
from r32spec import blocks, test_signs, R
from replaytail32 import counts


from replaypoint32 import decode


def node(r,m,y,branch,far=None,edge=None):
    assert (r,branch) in [(4,'plain'),(5,'plain'),(6,'plain'),(7,'plain'),(8,'near'),(8,'far')]
    if far is None:far=(branch=='far')
    if edge is None:edge=R(8,5) if branch=='near' else R(5)
    total={}
    i=tests=0
    assert len(y)==counts[r][0]
    for size,rows in blocks(r,m,edge=edge,price=0,strong=r==8,far=far):
        if size:
            assert len(rows)==size*(size+1)//2
            test_signs(size,y[i:i+len(rows)])
            tests+=1
        for row in rows:
            for k,x in row.items():
                if x:total[k]=total.get(k,0)+x*y[i]
            i+=1
    assert (i,len(total))==counts[r]
    assert not any(total.values()),(r,m,[k for k,v in total.items() if v][:3])
    return tests,len(total)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    from replaysecondmode32 import test
    print('independent second mode',test())
    n=a=c=0
    with gzip.open(Path(__file__).with_name("mode32.json.gz"),"rb") as f:
        for r,b in [(4,'plain'),(5,'plain'),(6,'plain'),(7,'plain'),(8,'far'),(8,'near')]:
            checks=ids=0
            for m in range(195,221):
                y=decode(f.readline(),r,m,b)
                j,k=node(r,m,y,b)
                checks+=j
                ids+=k
                n+=1
            print(r,b,checks,ids)
            a+=checks
            c+=ids
        assert not f.read(1)
    print('records, positive matrices, transfer checks',n,a,c)
