"""Raw-trace certificate systems at 96 orbitals."""
import gzip,json
from pathlib import Path
from verifycut32 import K, Row, one, parameters, pd
from verifysame32 import system as earlier
from verifytwelve28 import cap
from phasebound32 import bound,prices,seven,counts
from functools import cache

# (loss, 1000 times lower purity endpoint, ten times cutoff, shift cost)
cases={'P':(0,350,49,225),'Q':(505,235,38,110),'R':(540,0,38,110),
       'A':(0,1000,50,0),'B':(1080,550,42,225),'C':(1150,440,41,225),
       'D':(1200,360,40,225),'E':(1240,300,40,225),'F':(1260,250,39,225),
       'G':(1275,200,39,225),'H':(1290,140,39,225),'I':(1300,0,38,225)}
def gamma(b):
    return K(cases[chr(ord(b)-1)][1],1000) if cases[b][0] else K(64,3)


def limits(r,m,b,v,w):
    assert m==48 and 4<=r<=8
    if r<8:
        caps=parameters(r,16-r,32,v,w)[0]
        if r==7:
            assert b in ('P','Q','R') and v[3]<=600391072
            if b!='P':caps[2]=16-K(240*m+cases[b][0],m*m)
        else:assert b=='-'
        return caps
    assert v==[0,32,32,16] and all(type(x) is int for x in v)
    assert len(w)==6 and all(type(x)==int and x>0 for pair in w for x in pair)
    caps=[K(*pair) for pair in w]
    for i,j in enumerate((8,8,32,40,40,16)):
        cap(m,j,K(v[1+i%3],m),caps[i])
    assert b in list('ABCDEFGHI')
    h=cases[b][0]
    if h:
        caps[2]=16-K(240*m+h,m*m)
    return caps


def system(r,m,x,caps,b):
    c=caps[2]
    # Generate ordinary rows with a safe dummy cutoff and replace the last
    # scalar at the actual cutoff by recombining three six-by-six blocks.
    rows,sizes=earlier(r,m,K(11,2),caps)
    assert sizes[-8:]==[6]*7+[1]
    start=len(rows)-148
    p=K(240,m*(m-1))
    def moment(a,cost):
        V=[K(0),0,0,1,2-a,2-a]
        s=one*((c-p+a*cost)**2*(c-x))
        for i in range(6):
            for j in range(i+1):
                z=start+i*(i+1)//2+j
                term=rows[z+21]+(rows[z]+rows[z+42])*((x-c)/caps[5])
                s+=term*(V[i]*V[j])
        return s
    rows[-1]=moment(K(0),K(0))
    if b in cases and cases[b][3]:
        rows.append(moment(K(33,50),K(cases[b][3],10000)))
        sizes.append(1)
    if b in cases and cases[b][1]:
        rows.append(Row({(2,2,1):K(1)})-one*(K(512,m)+K(cases[b][1],1000)))
        sizes.append(1)
    return rows,sizes


def check(record):
    b,r,m,e,v,w,d,piv,Y=record
    assert r in range(4,9) and m==48 and e==(49 if b=='-' else cases[b][2])
    assert all(type(t) is int for t in [r,m,e,d,*piv,*Y]) and d>0
    assert piv==sorted(set(piv)) and 0<=min(piv) and max(piv)<len(Y)
    assert len(piv)==100+2*r and piv[:2]==[3,4]
    y=[x if i in piv else x*d for i,x in enumerate(Y)]
    caps=limits(r,m,b,v,w)
    rows,sizes=system(r,m,K(e,10),caps,b)
    tests=criteria(b,caps[2],K(e,10))
    assert len(y)==len(rows)==783+6*r+(b in list('PQABCDEFGH'))+(b in list('PQRBCDEFGHI'))
    pd(y,sizes)
    total={}
    for row,c in zip(rows,y,strict=True):
        for key,a in row.items():total[key]=total.get(key,0)+a*c
    assert not any(total.values()) and len(total)==len(piv)
    return len(rows),len(sizes),sum(sizes),len(total),tests


@cache
def criteria(b,c,x):
    from verifycut32 import spectral
    if b in ('-','P','A'):
        spectral(48,x,c)
        tests=0
    else:tests=counts(c,x,gamma(b))
    if b in list('PQRBCDEFGHI'):
        a=K(33,50)
        cost=K(cases[b][3],10000)
        p=K(240,48*47)
        assert 1<x<c<=11
        u=min(K(4,9),gamma(b)/(8*(x-1)))
        assert c-x<c-p and x>p
        assert (c-p)**2+2*a*(c-p)*(K(1,3)-c/33)+a*a*u<=(c-p+a*cost)**2
        assert (x-p)*(1-a/33)>0
    return tests


def records():
    with gzip.open(Path(__file__).with_name("phase32.jsonl.gz"),"rt") as f:
        return [json.loads(s) for s in f]


def cover(data):
    assert [row[:3] for row in data]==[[b,r,48] for r in range(4,9) for b in ('ABCDEFGHI' if r==8 else 'PQR' if r==7 else '-')]


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    data=records()
    cover(data)
    seven()
    table=prices()
    seq=[cases[b][:2] for b in 'ABCDEFGHI']
    for (h,g),(h1,g1) in zip(seq,seq[1:]):
        assert h<h1 and g>g1
        print('bound',h1,g,*bound(h1,g,table))
    stats=[]
    for record in data:
        stats.append(check(record))
        print(*record[:4],*stats[-1])
    print('records, multipliers, positive blocks, pivots, coordinates, counts',len(data),[sum(a) for a in zip(*stats)])
