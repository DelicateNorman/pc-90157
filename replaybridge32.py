"""Separate reconstruction in weights, complementary cubics and reversed pivots."""
import gzip
import json
from pathlib import Path
from r32spec import blocks, test_signs, Z
from replaytail32 import counts
from r32spec import R, value, Sum


def node(r,m,y,price=265):
    total={}
    i=0
    for _,rows in blocks(r,m):
        for row in rows:
            if i==counts[r][0]-1:
                gap=Sum({(2,1):1,():32-(2*m-32)-R(512,m)})
                row=row+gap*(price-300)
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
    a=Poly([1600,800])
    b=Poly([1,1])
    pos=count=0
    for size,rows in blocks(cut,1600):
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
    from replaybridgemoment32 import test
    print("independent moment test",test())
    total=signs=0
    for file,indices in [('bridge32a.json.gz',range(4,7)),('bridge32b.json.gz',range(7,9))]:
        with gzip.open(Path(__file__).with_name(file),'rt') as f:
            for r,line in zip(indices,f,strict=True):
                k,y=json.loads(line)
                assert k==r and len(y)==counts[r][0]
                a=coefficients(r,y)
                signs+=a
                count=sum(node(r,m,y) for m in [*range(800,1601,2),801,857,859,1599])
                print(r,a,count)
                total+=count
    print('405 nodes per cut; coefficient matrices, transfer checks',signs,total)
