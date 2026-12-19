"""Raw-trace certificate systems at 100 orbitals."""
import gzip,json
from pathlib import Path
from verifycut32 import K, Row, one, parameters, pd
from verifysame32 import system as earlier
from verifytwelve28 import cap
from outerbound32 import bound

cases={'A':(0,700),'B':(910,520),'C':(990,405),'D':(1060,330),'E':(1100,245),'F':(1140,0)}


def limits(r,m,b,v,w):
    assert m==50 and 4<=r<=8
    if r<8:
        assert b=='-'
        return parameters(r,16-r,34,v,w)[0]
    assert v==[0,34,34,18] and all(type(x) is int for x in v)
    assert len(w)==6 and all(type(x)==int and x>0 for pair in w for x in pair)
    caps=[K(*pair) for pair in w]
    for i,j in enumerate((8,8,34,42,42,16)):
        cap(m,j,K(v[1+i%3],m),caps[i])
    assert b in cases
    h,_=cases[b]
    if h:
        caps[2]=16-K(240*m+h,m*m)
    return caps


def system(r,m,x,caps,b):
    rows,sizes=earlier(r,m,x,caps)
    if b in cases and cases[b][1]:
        rows.append(Row({(2,2,1):K(1)})-one*(K(512,m)+K(cases[b][1],1000)))
        sizes.append(1)
    return rows,sizes


def check(record):
    b,r,m,e,v,w,d,piv,Y=record
    assert r in range(4,9) and m==50 and e==49+(r==8)+(b in ("D","E","F"))
    assert all(type(t) is int for t in [r,m,e,d,*piv,*Y]) and d>0
    assert piv==sorted(set(piv)) and 0<=min(piv) and max(piv)<len(Y)
    assert len(piv)==100+2*r and piv[:2]==[3,4]
    y=[x if i in piv else x*d for i,x in enumerate(Y)]
    caps=limits(r,m,b,v,w)
    rows,sizes=system(r,m,K(e,10),caps,b)
    assert len(y)==len(rows)==783+6*r+(b in ('A','B','C','D','E'))
    pd(y,sizes)
    total={}
    for row,c in zip(rows,y,strict=True):
        for key,a in row.items():total[key]=total.get(key,0)+a*c
    assert not any(total.values()) and len(total)==len(piv)
    return len(rows),len(sizes),sum(sizes),len(total)


def records():
    with gzip.open(Path(__file__).with_name("outer32.jsonl.gz"),"rt") as f:
        return [json.loads(s) for s in f]


def cover(data):
    assert [row[:3] for row in data]==[[b,r,50] for r in range(4,9) for b in ('ABCDEF' if r==8 else '-')]


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    data=records()
    cover(data)
    for (h,g),(h1,g1) in zip(cases.values(),list(cases.values())[1:]):
        assert h<h1 and g>g1
        print('bound',h1,g,bound(h1,g))
    stats=[]
    for record in data:
        stats.append(check(record))
        print(*record[:4],*stats[-1])
    print('records, multipliers, positive blocks, pivots, coordinates',len(data),[sum(a) for a in zip(*stats)])
