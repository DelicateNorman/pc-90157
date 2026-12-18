"""Thirty particles in 1000 or more orbitals. Run with assertions enabled."""
import gzip
import json
from pathlib import Path
from verifywindow30 import P, positive, clear, scalar, system

cases={4:(239,90),5:(251,95),6:(259,97),7:(267,99)}


def data():
    with gzip.open(Path(__file__).with_name('tail30.json.gz'),'rt') as f:
        for r,line in zip(range(4,8),f,strict=True):
            cut,a=json.loads(line)
            assert cut==r and len(a)==cases[r][0]
            assert all(type(p) is list and all(type(c) is int for c in p) for p in a)
            yield r,a


def identity(cut,raw,y):
    assert len(y)==len(raw)==cases[cut][0]
    # Cheap endpoint rejection before the full polynomial products.
    point={}
    for p,row in zip(y,raw,strict=True):
        c=p(500)
        for k,a in row.items():point[k]=point.get(k,0)+c*a(500)
    assert not any(point.values())
    total={}
    for p,row in zip(y,raw,strict=True):
        for k,a in row.items():total[k]=total.get(k,P())+p*a
    assert len(total)==cases[cut][1] and not any(total.values())
    return len(total)


def signs(y,sizes):
    # Balance degrees by diagonal congruence. Across opposite parities,
    # write m=5*t^2, t>=10; otherwise work in m>=500 directly.
    pos=5
    checked=odd_blocks=0
    for n in sizes:
        end=pos+n*(n+1)//2
        block=y[pos:end]
        degrees=[block[(j+1)*(j+2)//2-1].degree() for j in range(n)]
        assert min(degrees)>=0
        d=max(degrees)
        shifts=[d-k for k in degrees]
        root=any(k%2 for k in shifts)
        odd_blocks+=int(root)
        X=P([0,1])
        polys=[]
        for i in range(n):
            for j in range(i+1):
                p=block[len(polys)]
                power=shifts[i]+shifts[j]
                if root:
                    g=p(5*X**2)*X**power
                    lo=10
                else:
                    g=p*X**(power//2)
                    lo=500
                assert g.degree()<=d*(1+root)
                polys.append(g(P([lo,1])))
        for h in range(d*(1+root)+1):
            positive([[polys[max(i,j)*(max(i,j)+1)//2+min(i,j)][h]
                       for j in range(n)] for i in range(n)])
            checked+=1
        pos=end
    assert pos==len(y)
    return checked,odd_blocks


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    totals=[0]*6
    for r,a in data():
        rows,sizes=system(r,joint=True)
        y=list(map(P,a))
        raw=clear(rows)
        bound=max(p.degree()+max(x.degree() for x in row.values()) for p,row in zip(y,raw))
        assert bound<=410
        stats=(len(y),len(sizes),identity(r,raw,y),scalar(r),*signs(y,sizes))
        print(r,stats,'degree',max(p.degree() for p in y),'cleared degree bound',bound)
        totals=[a+b for a,b in zip(totals,stats)]
    print('polynomials, blocks, zero coordinates, scalar tests, sign matrices, mixed parity',totals)
