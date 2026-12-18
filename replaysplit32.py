"""Separate reconstruction in weights, complementary cubics and reversed pivots."""
import gzip
import json
from pathlib import Path
from r32spec import blocks, test_signs, Z
from replaytail32 import counts
from r32spec import R, value, Sum


def node(r,m,y,branch,margin=R(1,100)):
    total={}
    i=0
    for _,rows in blocks(r,m,edge=R(8,5) if branch=='low' else R(5),price=0):
        for row in rows:
            if i==6+2*(16+r) and branch=='high':
                assert row=={():1}
                row=Sum({(2,1):1,():64-2*m-R(512,m)-margin})
            v=value(y[i],m)
            for k,x in row.items():
                if x:total[k]=total.get(k,0)+x*v
            i+=1
    assert (i,len(total))==counts[r] and i==len(y)
    assert not any(total.values()),(r,m,[k for k,v in total.items() if v][:3])
    return len(total)


def coefficients(cut,y):
    from flint import fmpz_poly as Poly
    # Homogenize directly by Horner at the reversed endpoints.
    a=Poly([800,350])
    b=Poly([1,1])
    pos=count=0
    for size,rows in blocks(cut,800):
        entries=y[pos:pos+len(rows)]
        pos+=len(rows)
        if not size:continue
        d=max(len(p) for p in entries)-1
        assert d>=0
        vals=[]
        for p in entries:
            q=Poly([])
            s=Poly([1])
            for j in range(d,-1,-1):
                q=q*a
                if j<len(p) and p[j]:q+=s*p[j]
                s*=b
            vals.append(q)
        for j in range(d+1):
            test_signs(size,[Z(int(v[j])) for v in vals])
            count+=1
    assert pos==len(y)
    return count


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    from replaysplitmoment32 import test
    print("independent moment test",test())
    total=signs=0
    for file,indices in [('split32a.json.gz',[(i,'plain') for i in (4,5,6)]),
                         ('split32b.json.gz',[(7,'plain'),(8,'high'),(8,'low')])]:
        with gzip.open(Path(__file__).with_name(file),'rt') as f:
            for (r,branch),line in zip(indices,f,strict=True):
                k,b,y=json.loads(line)
                assert k==r and b==branch and len(y)==counts[r][0]
                a=coefficients(r,y)
                signs+=a
                count=sum(node(r,m,y,branch) for m in range(350,801))
                print(r,branch,a,count)
                total+=count
    print('451 dimensions per system; coefficient matrices, transfer checks',signs,total)
