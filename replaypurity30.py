"""Transfer coordinates, independent purity and cutoff rows, full phase interpolation."""
from fractions import Fraction as Q
from math import comb as C, prod
from pathlib import Path
from functools import cache
import json
import gzip
from replayedges30 import R, Sum, unit, test_signs, validate, excess, alternate
from replayinner30 import treecheck


@cache
def leaves(ks,eta,P,raw):
    return treecheck(json.loads(raw),ks,eta,P)


def active(ks,v,H,P,lp,rho):
    from math import isqrt
    m=sum(ks)
    eta=[R(t,10**9) for t in v[1:]]
    tau=1-R(2,m+1-min(ks))
    def up(t):return R(isqrt(int(t*10**20))+1,10**10)
    cap=up(H*(R(1,3)+tau*H)/(R(1,2)-H+(R(3,2)+3*tau)*H*H))
    S=[j*cap for j in range(m+1)]
    for d,row in enumerate(lp):
        n=m-d
        a,b,c,u,*z=[R(x,10**7) for x in row]
        assert len(z)==7 and min(z)>=0
        rate=z.pop()
        # Bound the expectation by the smaller of the two particles per
        # omitted pair and the trace-Cauchy estimate.
        bound=min(2*d,2*d-R(30*d,m)+up(2*d*rho*(1-R(d,m))))
        for i,k in enumerate(ks):
            for w in range(min(2*k,2*d)+1):
                for degree in range(w%2,min(2*k-w,2*n-2*k+w)+1,2):
                    j=(2*k-w-degree)//2
                    gain=R(j*(n-degree+1-j),n)
                    price=[a,b,c][i]+u*w+(w*rate if i==2 else 0)
                    if not degree:
                        for p in range(3):
                            if w in {0,2*d} or (w==2 and p==i):
                                price+=z[p]*R(C(n,j),C(m,k))
                        if w in {0,2*d,2}:price+=z[3+i]*R(C(n,j),C(m,k))
                    assert gain<=price
        S[n]=min(S[n],up((a+b+c+bound*rate+2*d*u+sum(z[:3])*P+
                     sum(p*t*t for p,t in zip(z[3:],eta)))*n/3))
    j=0;cost=0
    while j<m:
        t,i=max(((S[i]-S[j])/(i-j),i) for i in range(j+1,m+1))
        cost+=(i-j)*max(0,t)**2
        if t<=0:break
        j=i
    assert cost<H,(m,float(cost-H))
    return H-cost


def augmented(r,m,edge,caps,h,xi,lo):
    parts=list(alternate(r,m,edge,caps,h))
    if h:
        dim,col=parts[-2]
        assert dim==6
        # Recover Tr U^2 from Tr[U_i (H-U)] in the first column.
        ks=(r,15-r,m-15)
        t=R(sum(k*(2*k-1) for k in ks),3)
        H=R(h,10000)
        mu=R(sum(k*(k-1) for k in ks),3*m*(m-1))
        sq=unit*(t*H)-sum(col[i] for i in (1,3,6))*R(1,6)
        diff=sq+unit*(mu**2*m*(2*m-1)-2*t*mu-(H-mu)**2)
        parts[-1][1][0]+=diff*R(xi-245,100)
    yield from parts
    if lo:
        row=Sum({(2,s):s*(61-s) for s in range(2,31,2)})
        yield 1,[row-unit*(900+R(450,m)+R(lo,1000))]


def replay(record):
    r,m,e,v,w,hu,p,lp,lines,d,piv,Y,tree,lo,hi,xi=record
    assert all(type(a) is int for a in [lo,hi,xi,p]) and 0<=lo<hi<=30000
    assert r in (5,6,7) and 44<=e<=55
    assert m in (33,34)
    if hu:
        assert len(lp)==16 and r>5 and xi>100 and len(lines)==59 and 0<p<300
        stats=scalar(record)
    else:
        assert hu==p==xi==0 and not lp and not lines and not tree
        stats=(0,0,R(1),R(1))
    assert hu>=0
    assert d>0 and all(type(t) is int for t in [m,r,e,hu,*Y,d,*piv])
    assert len(piv)==[104,106,108,110][r-4]+min(m-30,0) and set(piv)<=set(range(len(Y)))
    assert all(i<j for i,j in zip(piv,piv[1:]))
    Y=[x*d for x in Y]
    for i in piv:Y[i]//=d
    validate(r,m,v,w)
    caps=[R(x,y) for x,y in w]
    edge=R(e,10)
    excess(m,caps[2],edge)
    total=Sum()
    count=pos=0
    for dim,rows in augmented(r,m,edge,caps,hu,xi,lo):
        cs=Y[pos:pos+len(rows)]
        assert len(cs)==len(rows)
        test_signs(dim,cs)
        for x,row in zip(cs,rows,strict=True):
            for t,v0 in row.items():total[t]=total.get(t,0)+x*v0
        pos+=len(rows)
        count+=dim
    assert pos==len(Y) and len(total)==len(piv)
    assert not any(total.values()),(r,m,e,[i for i,v in total.items() if v][:4])
    return pos,count,len(total),*stats


def tail(ks,H,lines,x):
    m=sum(ks)
    tau=1-R(2,m+1-min(ks))
    G=lambda u:(R(1,3)+tau*u)/(R(1,2)-u+(R(3,2)+3*tau)*u*u)
    assert x<H
    slacks=[]
    for s in range(2,61):
        d=x if s==60 else H
        e=G(d)+(s-1)*G(x)
        A=[];B=[]
        for k,ys in zip(ks,lines[s-2],strict=True):
            def cf(i):
                t=i*(m+1-k+i)
                return R(t-2*i-2,t)
            def upper(deg,i):
                return sum(prod(cf(y) for y in range(i,t))*(1+(deg-2*t)*e/t)
                           for t in range(i,1+deg//2))
            # Combine the five linear inequalities in forward order.
            assert len(ys)==5 and all(type(t) is int for t in ys)
            weights=[]
            for i in range(1,6):
                y=R(ys[i-1],10**6)
                # Record the data here; eliminate the bidiagonal terms by
                # a determinant recurrence below.
                weights.append((y,cf(i),prod(upper(2*k-1,j) for j in range(1,i+1))/i))
            D=[R(0)]*7
            D[6]=R(1)
            for i in (5,4,3,2,1):
                y,c,_=weights[i-1]
                n=upper(2*k,6) if i==5 else weights[i][0]**2*D[i+2]
                D[i]=(2*y-1)*D[i+1]-c*n
                assert D[i]>0
            A.append(weights[0][0]**2*D[2]/D[1])
            B.append(sum(weights[i][2]*D[i+2]*prod(t[1] for t in weights[:i]) for i in range(5))/D[1])
        slacks.append(3*(d+(s-1)*x)-sum(A)-2*s*max(B))
    assert min(slacks)>0
    return min(slacks)/3

def scalar(rec):
    r,m,b,v,w,h,p,l,y,*_=rec
    ks=(r,15-r,m-15);H=R(h,10000);P=R(p,100)
    eta=[-(-t//10**6) for t in v[1:]]
    return (*leaves(ks,tuple(eta),Q(p,100),json.dumps(rec[12])),
            active(ks,v,H,P,l,R(rec[14],1000)),tail(ks,H,y,R(rec[15],100)))


def coverage(data):
    expected={(r,m) for r in (5,6,7) for m in (33,34)}
    assert set(tuple(rec[:2]) for rec in data)==expected
    for r,m in expected:
        end=0
        for a,b in sorted(t[13:15] for t in data if t[:2]==[r,m]):
            assert a==end and b>a
            end=b
        assert end==30000


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    with gzip.open(Path(__file__).with_name('purity30.jsonl.gz'),'rt') as f:
        data=list(map(json.loads,f))
    coverage(data)
    stats=list(zip(*(replay(rec) for rec in data)))
    print(len(data),'transfer records; multipliers, signs, coordinates, null and tangent leaves',
          [sum(a) for a in stats[:5]])
    print('minimum margins, floors times 10^6:',[int(min(a)*10**6) for a in stats[5:]])
