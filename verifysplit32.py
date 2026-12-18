"""Finite interval of polynomial certificates for 32 particles. Run with assertions enabled."""
import gzip
import json
from pathlib import Path
from v32spec import P, positive, system as prior, Row, R, K, C, m
from verifytail32 import cases, identity

LO=350
series=(
    ('split32a.json.gz',((4,'plain'),(5,'plain'),(6,'plain'))),
    ('split32b.json.gz',((7,'plain'),(8,'high'),(8,'low'))),
)


def system(cut,branch,ordinary=False):
    assert (cut in range(4,8) and branch=='plain') or (cut==8 and branch in ('high','low'))
    rows,sizes=prior(cut,ordinary,edge=K(8,5) if branch=='low' else K(5),price=0)
    if branch=='high':
        idx=6+2*(16+cut)
        assert list(rows[idx])==[()]
        rows[idx]=Row({(2,2,1):K(1),():-K(2*(m-16)**2,m)-K(1,100)})
    return rows,sizes


def data():
    for file,indices in series:
        with gzip.open(Path(__file__).with_name(file),'rt') as f:
            for (r,branch),line in zip(indices,f,strict=True):
                cut,label,a=json.loads(line)
                assert cut==r and label==branch and len(a)==cases[r][0]
                assert all(type(p) is list and all(type(c) is int for c in p) for p in a)
                yield r,branch,a


def strict(q):
    def ok(p):
        z=p(P([LO,1]))
        assert z[0]>0 and all(x>=0 for x in z.coeffs())
    ok(q.a)
    ok(q.b)


def scalar(cut):
    j=(cut,16-cut,m-16)
    s=1-K(11,2*m)
    a=1-K(14,m)
    o=[K(q,m-q) for q in j]
    p=[C(q,2)/C(m-q,2) for q in j]
    y=3*s/(2-s)
    t=(y-a)**2
    tests=[s-K(1,2),1-s,s*s-s+2*o[0]*o[1]*o[2],s*s-p[0]*p[1],
           s**3-s*sum(p[i]*p[i-1] for i in range(3))-2*p[0]*p[1]*p[2],
           a,1-a,y-a,4*a-t,4-t,(4*a-t)**2-o[0]*o[1]*(4-t)**2]
    c=K(16*(m-15),m)
    d=c-K(330,m*m)
    L=m*(c-1+a*a)/d
    J=16*(16-d)/15
    tests.extend([d-K(15),c-d,J,L-4*J,256-L*J])
    A=B=K(0)
    for i in range(16,1,-1):
        r=1-K(2*(i+1),i*(m-15+i))
        tests.extend([r,1-r])
        A,B=1+r*A,K(2*(16-i),i)+r*B
    x=K(5)
    u=K(1,4*(d-1))
    v=K(1,4*(x-1))
    tests.extend([x-(B+30)*v,
                  d+3*x-1-A-(B+30)*(u+3*v)+30*v,
                  2*(d+x-1-A)-(2*B+30)*(u+v)])
    for v in tests:strict(v)
    return len(tests)


def clear(rows):
    den=P([1])
    for row in rows:
        for v in row.values():den=den//den.gcd(v.b)*v.b
    strict(R(den))
    return [{k:v.a*(den//v.b) for k,v in row.items()} for row in rows]


def signs(polys,sizes,lo=350,hi=800):
    start=5
    count=0
    for n in sizes:
        end=start+n*(n+1)//2
        block=polys[start:end]
        d=max(v.degree() for v in block)
        assert d>=0
        a=[]
        # (1+z)^d p(lo+(hi-lo)z/(1+z)).
        for v in block:
            t=v(P([hi,lo-hi]))
            a.append(P([t[i] for i in range(d,-1,-1)])(P([1,1])))
        for h in range(d+1):
            positive([[a[max(i,j)*(max(i,j)+1)//2+min(i,j)][h]
                         for j in range(n)] for i in range(n)])
            count+=1
        start=end
    assert start==len(polys)
    return count


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    from splitmoment32 import certificate
    print('conditional excess',certificate())
    totals=[0]*5
    for r,branch,a in data():
        rows,sizes=system(r,branch)
        y=list(map(P,a))
        raw=clear(rows)
        bound=max(p.degree()+max(x.degree() for x in row.values()) for p,row in zip(y,raw))
        assert bound<=450
        stats=(len(y),len(sizes),identity(r,raw,y),scalar(r),signs(y,sizes))
        print(r,branch,stats,'degree',max(p.degree() for p in y),'cleared degree bound',bound)
        totals=[a+b for a,b in zip(totals,stats)]
    print('polynomials, blocks, zero coordinates, scalar tests, sign matrices',totals)
