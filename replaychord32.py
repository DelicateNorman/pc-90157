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
    n=width(cut,case)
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


limits=[600,800,1150,1500,1800,2000,2500]
edges=[R(13,5),R(3),R(18,5),R(21,5),R(9,2),R(51,10),R(5)]


def setup(r,b):
    if r<8:
        assert r in range(4,8) and b=='plain'
        return (560 if r==7 else 330,0),R(5)
    assert r==8 and b in list('ABCDEFG')
    j=ord(b)-65
    return (limits[j],(limits+[0])[j+1]),edges[j]


def width(cut,b):
    return 281 if cut==8 and b!='G' else counts[cut][0]


def node(r,m,y,branch,forced=None,edge=None):
    param,x=setup(r,branch)
    if forced is not None:param=forced
    if edge is None:edge=x
    total={}
    i=tests=0
    assert len(y)==width(r,branch)
    for size,rows in blocks(r,m,edge=edge,price=0,chord=param):
        if size:
            assert len(rows)==size*(size+1)//2
            test_signs(size,y[i:i+len(rows)])
            tests+=1
        for row in rows:
            for k,x in row.items():
                if x:total[k]=total.get(k,0)+x*y[i]
            i+=1
    assert (i,len(total))==(width(r,branch),counts[r][1])
    assert not any(total.values()),(r,m,[k for k,v in total.items() if v][:3])
    return tests,len(total)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    from replaychordbound32 import test
    print('independent spectral checks',test())
    n=a=c=0
    for file,cases in [('chord32a.json.gz',[(i,'plain') for i in range(4,8)]+[(8,'A'),(8,'B')]),
                       ('chord32b.json.gz',[(8,s) for s in 'CDEFG'])]:
        with gzip.open(Path(__file__).with_name(file),'rb') as f:
            for r,b in cases:
                checks=ids=0
                for m in range(130,196):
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
