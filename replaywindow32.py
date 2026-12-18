"""Separate reconstruction in weights, complementary cubics and reversed pivots."""
import gzip
import json
from pathlib import Path
from r32spec import blocks, test_signs, Z
from replaytail32 import counts, node

def coefficients(cut,y):
    from flint import fmpz_poly as Poly
    # Homogenize directly by Horner at the reversed endpoints.
    a=Poly([3600,1600])
    b=Poly([1,1])
    pos=count=0
    for size,rows in blocks(cut,3600):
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
    from replaywindowmoment32 import test
    print("independent moment test",test())
    total=signs=0
    for file,indices in [('window32a.json.gz',range(4,7)),('window32b.json.gz',range(7,9))]:
        with gzip.open(Path(__file__).with_name(file),'rt') as f:
            for r,line in zip(indices,f,strict=True):
                k,y=json.loads(line)
                assert k==r and len(y)==counts[r][0]
                a=coefficients(r,y)
                signs+=a
                count=sum(node(r,m,y) for m in [*range(1600,3601,5),1601,1719,2262,3599])
                print(r,a,count)
                total+=count
    print('405 nodes per cut; coefficient matrices, transfer checks',signs,total)
