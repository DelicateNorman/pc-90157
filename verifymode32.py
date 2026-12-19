"""Integer certificates at all m=195,...,220; raw coordinates. Enable assertions."""
import gzip
import json
from pathlib import Path
from v32spec import system as prior, K, m, P, R, C
from verifypoint32 import unpack, identity, signs, cases

caseset=[(r,'plain') for r in range(4,8)]+[(8,'far'),(8,'near')]


def system(cut,branch,ordinary=False):
    assert (cut,branch) in caseset
    return prior(cut,ordinary,edge=K(8,5) if branch=='near' else K(5),
                 price=0,strong=cut==8,far=branch=='far')


def data():
    with gzip.open(Path(__file__).with_name("mode32.json.gz"),"rb") as f:
        for r,b in caseset:
            for x in range(195,221):
                line=next(f,None)
                assert line
                yield r,b,x,unpack((r,b,x),line)
        assert next(f,None) is None


def strict(q):
    for p in (q.a,q.b):
        z=p(P([195,1]))
        assert z[0]>0 and all(x>=0 for x in z.coeffs())


def scalar(cut,branch):
    j=(cut,16-cut,m-16)
    s=1-(K(8,m) if cut==8 else K(11,2*m))
    o=[K(q,m-q) for q in j]
    p=[C(q,2)/C(m-q,2) for q in j]
    y=3*s/(2-s)
    tests=[s-K(1,2),1-s,s*s-s+2*o[0]*o[1]*o[2],s*s-p[0]*p[1],
           s**3-s*sum(p[i]*p[i-1] for i in range(3))-2*p[0]*p[1]*p[2]]
    for i in (range(3) if cut==8 else (2,)):
        a=1-K((10,10,21)[i] if cut==8 else 14,m)
        t=(y-a)**2
        tests.extend([a,1-a,y-a,4*a-t,4-t,(4*a-t)**2-o[i-1]*o[i-2]*(4-t)**2])
        caps=[(j[i],150,2),(m-j[i],130,3)] if i<2 else [(j[i],600 if cut==8 else 330,3)]
        for q,loss,mode in caps:
            n=m-q
            c=K((q+1)*n,m)
            d=c-K(loss,m*m)
            L=m*(c-1+a*a)/d
            tests.extend([d-(14 if i==2 else 1),c-d])
            if mode==2:
                J=q*(1-d/(q+1))
                tests.extend([J,q*q*L-4*(q+1)**2*J,q*q-L*J])
            else:
                J=n*(n-d)/(n-1)
                tests.extend([J,L-4*J,n*n-L*J])
    d=K(16*(m-15),m)-K(600 if cut==8 else 330,m*m)
    if branch=='far':
        d-=K(3,200)
        tests.append(d-14)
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


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    from secondmode32 import prove
    print('second mode',prove())
    total=[0]*4
    for r,b,x,y in data():
        if x==195:
            rows,sizes=system(r,b)
            raw=clear(rows)
            print(r,b,'scalar tests',scalar(r,b))
            count=[0]*4
        stats=[1,len(y),signs(y,sizes),identity(r,x,raw,y)]
        count=[i+j for i,j in zip(count,stats)]
        total=[i+j for i,j in zip(total,stats)]
        if x==220:print(r,b,count)
    print('records, multipliers, positive blocks, zero coordinates',total)
