"""Second range of polynomial certificates for 32 particles. Run with assertions enabled."""
import gzip
import json
from pathlib import Path
from v32spec import P, positive, system, R, K, C, m
from verifytail32 import cases, identity

LO=3600
ROOT=60
assert ROOT**2==LO


def data():
    with gzip.open(Path(__file__).with_name('front32.json.gz'),'rt') as f:
        for r,line in zip(range(4,9),f,strict=True):
            cut,a=json.loads(line)
            assert cut==r and len(a)==cases[r][0]
            assert all(type(p) is list and all(type(c) is int for c in p) for p in a)
            yield r,a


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


def signs(y,sizes):
    # Balance degrees by diagonal congruence. Across opposite parities,
    # write m=t^2, t>=ROOT; otherwise work in m>=LO directly.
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
                    g=p(X**2)*X**power
                    lo=ROOT
                else:
                    g=p*X**(power//2)
                    lo=LO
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
    from frontmoment32 import certificate
    print('weighted spectrum',certificate())
    totals=[0]*6
    for r,a in data():
        rows,sizes=system(r)
        y=list(map(P,a))
        raw=clear(rows)
        bound=max(p.degree()+max(x.degree() for x in row.values()) for p,row in zip(y,raw))
        assert bound<=410
        stats=(len(y),len(sizes),identity(r,raw,y),scalar(r),*signs(y,sizes))
        print(r,stats,'degree',max(p.degree() for p in y),'cleared degree bound',bound)
        totals=[a+b for a,b in zip(totals,stats)]
    print('polynomials, blocks, zero coordinates, scalar tests, sign matrices, mixed parity',totals)
