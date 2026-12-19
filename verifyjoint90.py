"""Raw traces and ordered removal comparison at 90 orbitals."""
import gzip,json
from fractions import Fraction as K
from pathlib import Path
from functools import cache
from verifycut32 import Row,one,pd
from verifysame32 import system as earlier
from verifytwelve28 import cap
from jointexcess32 import counts,shifted,direct,local
from jointprofile32 import test
from nested32 import price
from jointsign32 import signs


def records():
    with gzip.open(Path(__file__).with_name('joint90.jsonl.gz'),'rt') as f:
        return [json.loads(s) for s in f]


def cover(data):
    assert len(data)==27 and data[-1][3]==0
    for i,row in enumerate(data):
        z,h,e,a,t,v,*_=row
        assert min(z,h,e,a,t)>=0 and e>=300 and (z==0)==(h==0)==(i==0)
        if i:assert z==data[i-1][3] and a<z


def system(r,m,x,caps,cost,lower):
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
    if cost:
        rows.append(moment(K(33,50),cost))
        sizes.append(1)
    if lower:
        rows.append(Row({(2,2,1):K(1)})-one*(K(512,m)+lower))
        sizes.append(1)
    return rows,sizes



def tables():
    linear=json.loads(Path(__file__).with_name('jactivity.json').read_text())
    mixed=json.loads(Path(__file__).with_name('jointprices.json').read_text())
    assert all(type(z) is int for row in linear+mixed for z in row)
    return linear,mixed

@cache
def bounds(h,e,z,t):
    d=K(21600-h,2025)
    g=K(z,1000)
    x=K(e,100)
    shifted(d,x,g,K(t,10000))
    s,c=counts(d,x,g)
    return s,c,test(d,g,*tables())


def verify(row):
    z,h,e,a,t,v,w,d,piv,Y=row
    assert min(z,h,e,a,t)>=0 and t>0 and d>0
    assert all(type(k) is int for k in [z,h,e,a,t,d,*piv,*Y,*v])
    assert len(piv)==116 and piv[:2]==[3,4] and piv==sorted(set(piv)) and max(piv)<len(Y)
    assert v==[29,45,223,1000]
    assert len(w)==6 and all(len(pair)==2 and all(type(z) is int and z>0 for z in pair) for pair in w)
    caps=[K(*p) for p in w]
    for i,j in enumerate((8,8,29,37,37,16)):
        cap(45,j,(K(29,45),K(29,45),K(223,1000))[i%3],caps[i])
    x=K(e,100)
    fee=K(t,10000)
    summary=(0,0,0)
    if h:
        caps[2]=K(21600-h,2025)
        summary=bounds(h,e,z,t)
    else:direct(caps[2],x,fee)
    rows,sizes=system(8,45,x,caps,fee,K(a,1000))
    y=[x if i in piv else d*x for i,x in enumerate(Y)]
    assert len(rows)==len(y)==832+bool(a)
    pd(y,sizes)
    total={}
    for m,c in zip(rows,y,strict=True):
        for i,r in m.items():total[i]=total.get(i,0)+c*r
    assert len(total)==len(piv) and not any(total.values())
    return len(rows),len(sizes),sum(sizes),len(total),*summary


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    data=records()
    cover(data)
    signs()
    print('local',local())
    linear,mixed=tables()
    print('prices',len(linear),len(mixed),*map(sum,zip(*map(price,mixed))))
    results=[]
    for row in data:
        results.append(verify(row))
        print(*row[:5],*results[-1])
    print('raw totals',len(data),list(map(sum,zip(*results))))
