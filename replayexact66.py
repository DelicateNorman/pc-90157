"""Transfer-weight replay, including the purity term, with optional gmpy2."""
from pathlib import Path
from math import comb as C
import gzip
import json
from replaymiddle66 import R, Sum, alternate, test_signs, value


def blocks(m):
    for i,(size,rows) in enumerate(alternate(m,R(33,10))):
        if i==43:
            assert size==1 and len(rows)==1
            rows=[rows[0]+Sum({(0,1):1280,():-R(92160,m)})]
        yield size,rows
    assert i==43


def node(m,y):
    pos=0
    total={}
    for _,rows in blocks(m):
        for row in rows:
            a=value(y[pos],m)
            for k,z in row.items():total[k]=total.get(k,0)+a*z
            pos+=1
    assert pos==len(y)==116
    assert len(total)==33 and not any(total.values())
    return len(total)


def spectral(s):
    # Expand the odd-sector product, then propagate ratios without floors.
    ratio=R(2399,200)+R(33*(s-1),10)
    amount=R(23,3300)*(10+43*(s-1))
    for t in range(1,13):
        assert ratio>0
        odd=sum(1+R((23-2*j)*5*s,46*j) for j in range(t,12))
        amount=amount*odd/ratio
        ratio-=1+amount/t
    assert ratio>0
    return ratio


def coefficients(y):
    # Extract reversed Taylor coefficients one entry at a time.
    pos=count=0
    for size,rows in blocks(30000):
        entries=y[pos:pos+len(rows)]
        pos+=len(rows)
        if not size:continue
        def degree(p):
            return max((i for i,v in enumerate(p) if v),default=-1)
        degrees=[degree(entries[(j+1)*(j+2)//2-1]) for j in range(size)]
        assert min(degrees)>=0
        D=max(degrees)
        arrays=[]
        for i in range(size):
            for j in range(i+1):
                p=entries[len(arrays)]
                offset=degrees[i]+degrees[j]
                assert not any(p) or (offset%2==0 and 2*degree(p)<=offset)
                f=[0]*(D+1)
                for k,v in enumerate(p):
                    if v:
                        l=k+D-offset//2
                        t=v
                        for h in reversed(range(l+1)):
                            f[D-h]+=C(l,h)*t
                            t*=30000
                arrays.append(f)
        for matrix in zip(*arrays,strict=True):
            test_signs(size,matrix)
            count+=1
    assert pos==len(y)
    return count


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    with gzip.open(Path(__file__).with_name('exact66.json.gz'),'rt') as f:y=json.load(f)
    assert max(map(len,y))<=73 and len(y)==116
    print('unrounded spectral minimum',float(min(spectral(i) for i in range(2,84))))
    print(coefficients(y),'reversed coefficients')
    print(sum(node(m,y) for m in range(30000,30133)),'transfer coordinates')
