"""Raw-trace certificate systems at 98 orbitals."""
import gzip,json
from pathlib import Path
from verifycut32 import K, Row, one, parameters, pd
from verifysame32 import system as earlier
from verifytwelve28 import cap
from blendbound32 import bound,prices,seven

cases={'P':(0,300),'Q':(500,0),'A':(0,850),'B':(950,650),'C':(1080,520),
       'D':(1150,465),'E':(1180,415),'F':(1210,370),'G':(1225,320),
       'H':(1240,270),'I':(1250,200),'J':(1260,0)}


def limits(r,m,b,v,w):
    assert m==49 and 4<=r<=8
    if r<8:
        caps=parameters(r,16-r,33,v,w)[0]
        if r==7:
            assert b in ('P','Q') and v[3]<=606151630
            if b=='Q':caps[2]=16-K(240*m+500,m*m)
        else:assert b=='-'
        return caps
    assert v==[0,33,33,17] and all(type(x) is int for x in v)
    assert len(w)==6 and all(type(x)==int and x>0 for pair in w for x in pair)
    caps=[K(*pair) for pair in w]
    for i,j in enumerate((8,8,33,41,41,16)):
        cap(m,j,K(v[1+i%3],m),caps[i])
    assert b in list('ABCDEFGHIJ')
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
    assert r in range(4,9) and m==49 and e==49+(r==8)+(b in list('CDEFGHIJ'))
    assert all(type(t) is int for t in [r,m,e,d,*piv,*Y]) and d>0
    assert piv==sorted(set(piv)) and 0<=min(piv) and max(piv)<len(Y)
    assert len(piv)==100+2*r and piv[:2]==[3,4]
    y=[x if i in piv else x*d for i,x in enumerate(Y)]
    caps=limits(r,m,b,v,w)
    rows,sizes=system(r,m,K(e,10),caps,b)
    assert len(y)==len(rows)==783+6*r+(b in list('PABCDEFGHI'))
    pd(y,sizes)
    total={}
    for row,c in zip(rows,y,strict=True):
        for key,a in row.items():total[key]=total.get(key,0)+a*c
    assert not any(total.values()) and len(total)==len(piv)
    return len(rows),len(sizes),sum(sizes),len(total)


def records():
    with gzip.open(Path(__file__).with_name("blend32.jsonl.gz"),"rt") as f:
        return [json.loads(s) for s in f]


def cover(data):
    assert [row[:3] for row in data]==[[b,r,49] for r in range(4,9) for b in ('ABCDEFGHIJ' if r==8 else 'PQ' if r==7 else '-')]


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    data=records()
    cover(data)
    seven()
    table=prices()
    seq=[cases[b] for b in 'ABCDEFGHIJ']
    for (h,g),(h1,g1) in zip(seq,seq[1:]):
        assert h<h1 and g>g1
        print('bound',h1,g,*bound(h1,g,table))
    stats=[]
    for record in data:
        stats.append(check(record))
        print(*record[:4],*stats[-1])
    print('records, multipliers, positive blocks, pivots, coordinates',len(data),[sum(a) for a in zip(*stats)])
