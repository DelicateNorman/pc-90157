"""Independent arithmetic, paired test, corruptions and the cap boundary."""
from fractions import Fraction as R
from math import comb as C,prod
from decimal import Decimal as D,localcontext
import verifypoint32 as V
import replaypoint32 as W
from checktail32 import reject
import io,json,gzip
from pathlib import Path


def trial(cut,m,rows,sizes,ordinary,branch):
    q=(cut,16-cut,m-16)
    # Paired split spectrum, primitive degree u=h-2t with t full pairs.
    def eig(r,k,t):
        u=k-2*t
        if r<u+t or m-r<t:return R(0)
        return R(C(m-u,r-u-t)*C(m-r+t,t)**2,C(m-u,t)*C(m,r))
    def dim(u):return C(2*m,u)-(C(2*m,u-2) if u>1 else 0)
    def mixed(i,j,k):
        for a in (i,j):
            assert sum(dim(k-2*t)*eig(q[a],k,t) for t in range(k//2+1))==C(2*q[a],k)
        return sum(dim(k-2*t)*eig(q[i],k,t)*eig(q[j],k,t) for t in range(k//2+1))
    def cub(i,t):
        return eig(q[i-1],2,t) if i<4 else R(q[i-4],m)
    def coord(key):
        if not key:return R(1)
        if len(key)==3:return mixed(*key)
        return sum(dim(2-2*t)*prod(cub(i,t) for i in key[1:]) for t in (0,1))

    def eval0(p):return R(int(p.a(m)),int(p.b(m)))
    x={k:coord(k) for k in set().union(*rows)}
    values=[sum(eval0(a)*x[k] for k,a in row.items()) for row in rows]
    one=6+2*(16+cut)
    assert values[:one]==[0]*one and values[one]==(R(-1,25) if branch=='high' else 1)
    # In the high branch a paired input violates the extra premise.
    if branch=='high':values[one]=0
    d=R(16*(m-15),m)
    p=R(240,m*(m-1))
    edge=R(2) if branch=='low' else R(5)
    g=lambda z:(z-p)**2*(z-edge)
    if not ordinary:
        assert values[-1]==g(d-R(600 if cut==8 else 330,m*m))-g(d)<0
        return len(values)
    assert values[-1]==0
    off=5
    for n in sizes:
        M=[[R(0)]*n for _ in range(n)]
        for i in range(n):
            for j in range(i+1):
                M[i][j]=M[j][i]=values[off]/(1+(i!=j))
                off+=1
        for i in range(n):
            a=M[i][i]
            assert a>=0
            if not a:assert not any(M[i][i:])
            else:
                for j in range(i+1,n):
                    for k in range(i+1,n):
                        M[j][k]-=M[j][i]*M[i][k]/a
    assert len(values)==off==V.cases[cut][0]
    return off


def checkcap(cut,m):
    # High precision cross-check of the unsquared tests and the original parabolas.
    with localcontext() as ctx:
        ctx.prec=100
        s=1-(D(8)/m if cut==8 else D(11)/(2*m))
        j=(cut,16-cut,m-16)
        o=[D(q)/(m-q) for q in j]
        p=[D(C(q,2))/C(m-q,2) for q in j]
        assert s>(1+(1-8*prod(o)).sqrt())/2
        A=sum(x*p[i-1] for i,x in enumerate(p))
        B=2*prod(p)
        root=D(2)
        for _ in range(32):root-=(root**3-A*root-B)/(3*root**2-A)
        assert abs(root**3-A*root-B)<D('1e-88') and root<s
        assert 3*root*root>A and root>0 and root*root>p[0]*p[1]
        checked=2
        for i in (range(3) if cut==8 else (2,)):
            v=prod(o[t] for t in range(3) if t!=i).sqrt()
            a=1-D(21 if i==2 else 10)/m if cut==8 else 1-D(14)/m
            assert 0<v<a<1 and a+2*((a-v)/(1-v)).sqrt()>3*s/(2-s)
            checked+=1
            spec=[(8,150,2),(m-8,130,3)] if i<2 else [(m-16,600 if cut==8 else 330,3)]
            for q,loss,mode in spec:
                n=m-q
                c=D(q+1)*n/m
                d=c-D(loss)/m**2
                assert 1<d<c
                L=(m*(c-1+a*a)/d).sqrt()
                if mode==2:
                    t=min((q*(1-d/(q+1))).sqrt(),L*q/(2*q+2))
                    assert 1+L*t-(1+D(1)/q)*t*t<d
                else:
                    t=min((n*(n-d)/(n-1)).sqrt(),L/2)
                    assert L*t-t*t+(n-d)/(n-1)<d
                checked+=1
    d=R(16*(m-15)*m-(600 if cut==8 else 330),m*m)
    a=1
    b=R(0)
    f=R(1)
    for i in range(2,17):
        a+=f
        b+=f*R(32-2*i,i)
        f*=1-R(2*i+2,i*(m-15+i))
    for s in range(2,100):
        u=R(1,4)/(d-1)+R(s-1,16)
        assert a+(b+R(30*(s-1),s))*u<d+(s-1)*5
    return checked,98


def stream_tests():
    # Remove, duplicate, reorder, or append records, then damage the packing.
    with gzip.open(Path(__file__).with_name('point32a.json.gz'),'rb') as f:
        seq=[next(f) for _ in range(131)]
    cases=[(4,'plain')]
    def test1(s):list(V.read(io.BytesIO(s),cases))
    def test2(s):list(W.archive(io.BytesIO(s),cases))
    count=0
    for bad in (seq[1:],seq[:-1],seq[:1]+seq,seq[::-1],seq+seq[:1]):
        s=b''.join(bad)
        count+=reject(test1,s)+reject(test2,s)
    r,b,m,h,p,y=json.loads(seq[0])
    for d,a,z in [(0,p,y),(-1,p,y),(h,p[:-1]+p[:1],y),(h,p[:-1]+[-1],y),
                  (h,p,y[:-1]),(h,p,y[:-1]+[True]),(h,p[1:],y)]:
        s=json.dumps([r,b,m,d,a,z]).encode()
        count+=reject(V.unpack,(r,b,m),s)+reject(W.decode,s,r,m,b)
    return count


def controls(r,b,x,raw,sizes,y,record):
    neg=[-p for p in y]
    V.identity(r,x,raw,neg)
    n=reject(V.signs,neg,sizes)+reject(W.node,r,x,neg,b)
    n+=reject(V.identity,r,x,raw,y[:-1])+reject(W.node,r,x,y[:-1],b)
    one=6+2*(16+r)
    for i in (0,3,5,one,one+1,one+6,one+10,one+11,one+13,one+14,len(y)-3,len(y)-5,len(y)-11,len(y)-29,len(y)-1):
        z=y.copy()
        z[i]+=1
        n+=reject(V.identity,r,x,raw,z)+reject(W.node,r,x,z,b)
    assert n==34
    _,_,_,factor,p,v=json.loads(record)
    q=next(j for j in range(len(y)) if j not in p)
    for d,a in [(factor+1,p),(factor,p[:-1]+[q])]:
        line=json.dumps([r,b,x,d,a,v])
        z=V.unpack((r,b,x),line)
        w=W.decode(line,r,x,b)
        assert z==w
        n+=reject(V.identity,r,x,raw,z)+reject(W.node,r,x,w,b)
    n+=reject(V.identity,r,x+1,raw,y)+reject(W.node,r,x+1,y,b)
    n+=reject(W.node,r,x,y,b,R(1,25),r==8,R(19,10))
    if r==8:
        other='low' if b=='high' else 'high'
        n+=reject(V.identity,r,x,V.clear(V.system(r,other)[0]),y)
        n+=reject(W.node,r,x,y,other)
        n+=reject(W.node,r,x,y,b,R(1,25),False)
        n+=reject(V.system,r,'plain')
        if b=='high':
            for wrong in (R(0),R(1,100),R(1,26)):
                n+=reject(W.node,r,x,y,b,wrong)
    return n


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    import pointmoment32 as P
    total=reject(P.trial,1)+reject(P.trial,249)+stream_tests()
    print('record and count rejections',total)
    entries=0
    for file,indices in V.series:
        with gzip.open(Path(__file__).with_name(file),'rt') as f:
            for r,b in indices:
                seq=[next(f) for _ in range(131)]
                m=309 if b=='high' else 239
                line=seq[m-220]
                y=V.unpack((r,b,m),line)
                rows,sizes=V.system(r,b)
                base,_=V.system(r,b,True)
                n=sum(trial(r,x,rr,sizes,t,b) for x in (220,239,309,349,350) for t,rr in enumerate([rows,base]))
                caps=list(map(sum,zip(*(checkcap(r,x) for x in range(220,351)))))
                bad=controls(r,b,m,V.clear(rows),sizes,y,line)
                print(r,b,'trial',n,'cap',caps,'rejections',bad)
                total+=bad
                entries+=n
    print('paired entries, corruptions including counts',entries,total)
