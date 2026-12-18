"""Verify both cuts at 177 <= m <= 315 in the raw trace basis of all28."""
from fractions import Fraction as K
from pathlib import Path
import gzip
import json
import verifytwelve28 as T
import verifydiag28 as D


def coverage(points):
    assert points==list(range(177,316))


def check(r,rec):
    assert r in (6,7)
    if r==6:
        h,*rec=rec
        assert type(h) is int and h==6
    mod=T if r==6 else D
    m,e,v,w,d,piv,Y=rec
    assert all(type(t) is int for t in [m,e,d,*piv,*Y])
    assert 177<=m<=315 and e==45 and d>0
    assert len(Y)==(682 if r==6 else 306)
    assert len(piv)==(94 if r==6 else (49 if m<=187 else 47))
    assert piv==sorted(set(piv)) and 0<=min(piv) and max(piv)<len(Y)
    active=set(piv)
    y=[x if i in active else x*d for i,x in enumerate(Y)]
    caps,checks=mod.parameters(14-r,m-14,v,w)
    rows,sizes=mod.system(m,K(e,10),caps,6)
    mod.pd(y,sizes)
    total={}
    for row,c in zip(rows,y,strict=True):
        for key,z in row.items():total[key]=total.get(key,0)+z*c
    assert len(total)==(94 if r==6 else 46) and not any(total.values())
    return len(rows),sum(sizes),len(total),checks


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    import sys
    for r in ([int(sys.argv[1])] if len(sys.argv)>1 else [6,7]):
        assert r in (6,7)
        tests=[0]*4
        points=[]
        totals=[0]*3
        with gzip.open(Path(__file__).with_name(f'range28-{r}.jsonl.gz'),'rt') as f:
            for line in f:
                rec=json.loads(line)
                points.append(rec[7-r])
                *values,checks=check(r,rec)
                for h in checks:tests[h]+=1
                totals=[a+b for a,b in zip(totals,values,strict=True)]
        coverage(points)
        print(r,len(points),'records, multipliers, minors, cancellations',totals,'cap counts',tests)
