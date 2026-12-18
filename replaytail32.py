"""Separate reconstruction in weights, complementary cubics and reversed pivots."""
import gzip
import json
from pathlib import Path
from math import comb
from functools import cache
from r32spec import blocks, value, test_signs, Z

comb=cache(comb)
counts={4:(241,92),5:(255,97),6:(263,100),7:(271,102),8:(278,104)}


def node(r,m,y):
    total={}
    i=0
    for _,rows in blocks(r,m):
        for row in rows:
            v=value(y[i],m)
            for k,x in row.items():
                if x:total[k]=total.get(k,0)+x*v
            i+=1
    assert (i,len(total))==counts[r] and i==len(y)
    assert not any(total.values()),(r,m,[k for k,v in total.items() if v][:3])
    return len(total)


def coefficients(r,y):
    pos=checks=mixed=0
    for n,rows in blocks(r,40000):
        entries=y[pos:pos+len(rows)]
        pos+=len(rows)
        if n==0:continue
        deg=[max((k for k,c in enumerate(entries[i*(i+3)//2]) if c),default=-1)
             for i in range(n)]
        assert min(deg)>=0
        d=max(deg)
        w=1 if all((h-deg[0])%2==0 for h in deg) else 2
        mixed+=w-1
        a=40000 if w==1 else 200
        b=1
        # Translate integer monomials individually using binomial coefficients.
        shifted=[]
        for i in range(n):
            for j in range(i+1):
                offset=w*d-w*(deg[i]+deg[j])//2
                out=[Z(0)]*(w*d+1)
                for k,c in enumerate(entries[len(shifted)]):
                    if not c:continue
                    top=w*k+offset
                    assert top<=w*d
                    term=Z(c)*b**k
                    for h in range(top,-1,-1):
                        out[h]+=term*comb(top,h)
                        term*=a
                shifted.append(out)
        for mat in zip(*shifted,strict=True):
            test_signs(n,mat)
            checks+=1
    assert pos==len(y)
    return checks,mixed


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    from repweight import test
    print("independent moment test",test())
    total=signs=odd=0
    with gzip.open(Path(__file__).with_name('tail32.json.gz'),'rt') as f:
        for r,line in zip(range(4,9),f,strict=True):
            k,y=json.loads(line)
            assert k==r and len(y)==counts[r][0]
            a,b=coefficients(r,y)
            signs+=a
            odd+=b
            count=sum(node(r,m,y) for m in [*range(40000,40441),42000,50000,10**6,10**10])
            print(r,a,b,count)
            total+=count
    print('445 nodes per cut; coefficient matrices, mixed parity, transfer checks',signs,odd,total)
