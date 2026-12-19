"""32 fermions in 140..200 orbitals (even). Exact raw trace verification."""
import gzip
import json
from pathlib import Path
from v32spec import K, P, R, C, m, system as prior
from verifytail32 import cases
from verifypoint32 import signs

LO,HI=70,100
# h, H, ten times the spectral cutoff
spec={(r,'plain'):(h,0,50) for r,h in enumerate([330,330,460,530],4)}
spec.update({(8,label):v for label,v in zip('ABCDEFGHIJK',[
    (550,700,14),(700,840,21),(840,970,27),
    (970,1110,34),(1110,1300,40),(1300,1600,48),(1600,0,50),
    (970,1250,24),(1250,1700,32),(1700,2200,39),(2200,0,50)],strict=True)})


def dims(b):
    if b in list('DEFG'):return range(70,83)
    if b in list('HIJK'):return range(83,101)
    return range(70,101)


series=[('orbital32.json.gz',list(spec))]


def size(r,b):
    return cases[r][0]+3*bool(spec[r,b][1])


def system(r,b,ordinary=False):
    assert (r,b) in spec
    h,H,x=spec[r,b]
    return prior(r,ordinary,edge=K(x,10),price=0,chord=(h,H))


def unpack(expected,line):
    r,label,x,d,p,w=json.loads(line)
    assert (r,label,x)==expected and type(r) is type(x) is type(d) is int and d>0
    n=size(r,label)
    b={4:79,5:84,6:87,7:89,8:91}[r]
    assert type(w) is type(p) is list and len(w)==n and len(p)==b
    assert all(type(z) is int for z in w+p)
    select=set(p)
    assert len(select)==b and set(range(5))<=select<=set(range(n))
    return [u if i in select else u*d for i,u in enumerate(w)]


def read(f,indices):
    for r,b in indices:
        for x in dims(b):
            line=next(f,None)
            assert line
            yield r,b,x,unpack((r,b,x),line)
    assert next(f,None) is None


def data():
    for file,indices in series:
        with gzip.open(Path(__file__).with_name(file),'rt') as f:
            yield from read(f,indices)


def strict(q,ms=range(70,101)):
    for p in (q.a,q.b):
        assert all(p(i)>0 for i in ms)


def scalar(cut,charge,ms):
    j=(cut,16-cut,m-16)
    s=1-(K(8,m-8)-K(1,100*m) if cut==8 else K(63*m+528,8*m*m) if cut==7 else K(79,10*m) if cut==6 else K(6,m))
    o=[K(q,m-q) for q in j]
    p=[C(q,2)/C(m-q,2) for q in j]
    y=3*s/(2-s)
    tests=[s-K(1,2),1-s,s*s-s+2*o[0]*o[1]*o[2],s*s-p[0]*p[1],
           s**3-s*sum(p[i]*p[i-1] for i in range(3))-2*p[0]*p[1]*p[2]]
    for i in (range(3) if cut>=7 else (2,)):
        a=1-K((10,10,21)[i] if cut==8 else (9,11,K(203,10))[i] if cut==7 else 18 if cut==6 else 14,m)
        t=(y-a)**2
        tests.extend([a,1-a,y-a,4*a-t,4-t,(4*a-t)**2-o[i-1]*o[i-2]*(4-t)**2])
        caps=[(j[i],150 if cut==8 else (115,180)[i],2),(m-j[i],130 if cut==8 else (100,160)[i],3)] if i<2 else [(j[i],{8:550,7:530,6:460}.get(cut,330),3)]
        for q,loss,mode in caps:
            n=m-q
            c=K((q+1)*n,m)
            d=c-K(loss,m*m)
            L=m*(c-1+a*a)/d
            tests.extend([d-(12 if i==2 else 1),c-d])
            if mode==2:
                J=q*(1-d/(q+1))
                tests.extend([J,q*q*L-4*(q+1)**2*J,q*q-L*J])
            else:
                J=n*(n-d)/(n-1)
                tests.extend([J,L-4*J,n*n-L*J])
    d=K(16*(m-15),m)-K(charge,m*m)
    tests.append(d-12)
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
    for v in tests:strict(v,ms)
    return len(tests)


def clear(rows):
    den=P([1])
    for row in rows:
        for v in row.values():den=den//den.gcd(v.b)*v.b
    strict(R(den))
    return [{k:v.a*(den//v.b) for k,v in row.items()} for row in rows]



def identity(r,b,x,raw,y):
    assert len(y)==len(raw)==size(r,b)
    total={}
    for row,v in zip(raw,y,strict=True):
        for k,p in row.items():total[k]=total.get(k,0)+p(x)*v
    assert len(total)==cases[r][1] and not any(total.values())
    return len(total)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    from orbitalbound32 import prove
    print('spectral checks',prove())
    total=[0]*4
    for r,b,x,y in data():
        if x==dims(b)[0]:
            rows,sizes=system(r,b)
            raw=clear(rows)
            print(r,b,'scalar tests',scalar(r,spec[r,b][0],dims(b)))
            count=[0]*4
        stats=[1,len(y),signs(y,sizes),identity(r,b,x,raw,y)]
        count=[i+j for i,j in zip(count,stats)]
        total=[i+j for i,j in zip(total,stats)]
        if x==dims(b)[-1]:print(r,b,count)
    print('records, multipliers, positive blocks, zero coordinates',total)
