"""Replay with active degrees instead of omitted degrees, and transfer weights."""
from fractions import Fraction as Q
from math import comb as C
from pathlib import Path
import gzip
import json
from replayedges30 import R, Sum, test_signs, validate, excess
from replaypurity30 import augmented, leaves, tail


def active(ks,v,H,P,lp,rho):
    from math import isqrt
    m=sum(ks)
    eta=[R(t,10**9) for t in v[1:]]
    tau=1-R(2,m+1-min(ks))
    def up(t):return R(isqrt(int(t*10**20))+1,10**10)
    assert H>=2 and 0<tau<1
    U=H+3*tau*H**2
    V=1-tau+6*tau*H
    W=(3*H-1)**2
    S=[R(0)]*(m+1)
    price0=S.copy()
    shift=S.copy()
    def occupation(n,step):
        y=max(R(1,3),1-R(15,m)-step/n)
        s=(1-y)/2
        assert y<1
        a=tau+(1-tau)*s
        b=tau+(1-tau)*y
        cap=2*s*(1-s)/a+y*(1-y)/b
        rise=tau*(1/a**2-1/b**2)/(1-tau)
        assert 0<cap<1 and rise>=0
        square=U/(V+W/cap)
        root=up(square)
        low=root-R(1,10**10)
        assert low**2<=square<root**2
        return n*root,low*W*rise/(2*cap*(V*cap+W))
    for d,row in enumerate(lp):
        n=m-d
        a,b,c,u,*z=[R(x,10**7) for x in row]
        assert len(z)==7 and min(z)>=0
        rate=z.pop()
        shift[n]=up(d*n*rho/(2*m))
        bound=2*d- R(30*d,m)+2*shift[n]
        for i,k in enumerate(ks):
            for b0 in range(2*n+1):
                w=2*k-b0
                if not 0<=w<=2*d:continue
                for degree in range(b0%2,min(b0,2*n-b0)+1,2):
                    j=(b0-degree)//2
                    gain=R(j*(n-degree+1-j),n)
                    price=[a,b,c][i]+u*w+(w*rate if i==2 else 0)
                    if not degree:
                        for p in range(3):
                            if w in {0,2*d} or (w==2 and p==i):
                                price+=z[p]*R(C(n,j),C(m,k))
                        if w in {0,2*d,2}:price+=z[3+i]*R(C(n,j),C(m,k))
                    assert gain<=price
        lin=up((a+b+c+bound*rate+2*d*u+sum(z[:3])*P+
                sum(p*t*t for p,t in zip(z[3:],eta)))*n/3)
        S[n],price0[n]=min(occupation(n,shift[n]),(lin,n*rate/(3*lin)))
    # Supporting vector obtained by maximal slopes. The omitted-count
    # multipliers are applied only at strict drops, including the last.
    j=0;weights=[]
    while j<m:
        t,i=max(((S[i]-S[j])/(i-j),i) for i in range(j+1,m+1))
        weights.extend([max(R(0),t)]*(i-j))
        j=i
    assert all(sum(weights[:i])>=S[i] for i in range(1,m+1))
    square=sum(t*t for t in weights)
    cost=R(0)
    a=R(0);coeff=[]
    for i in reversed(range(m)):
        diff=weights[i]-(weights[i+1] if i+1<m else 0)
        assert diff>=0
        a+=diff*price0[i+1]
        coeff.append(a)
        cost+=diff*(S[i+1]-price0[i+1]*shift[i+1])
    dev=sum((x-y)**2 for i,x in enumerate(coeff) for y in coeff[:i])/m
    total=cost+up(dev*rho/2)
    assert min(total,square)<H
    return H-min(total,square)


def replay(record):
    r,m,e,v,w,hu,p,lp,lines,d,piv,Y,tree,lo,hi,xi=record
    assert all(type(a) is int for a in [lo,hi,xi,p]) and 0<=lo<hi<=30000
    assert r in (5,6,7) and 44<=e<=55
    assert m in (36,42,43)
    if hu:
        assert len(lp)==m and r>5 and xi>100 and len(lines)==59 and 0<p<300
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


def scalar(rec):
    r,m,b,v,w,h,p,l,y,*_=rec
    ks=(r,15-r,m-15);H=R(h,10000);P=R(p,100)
    eta=[-(-t//10**6) for t in v[1:]]
    return (*leaves(ks,tuple(eta),Q(p,100),json.dumps(rec[12])),
            active(ks,v,H,P,l,R(rec[14],1000)),tail(ks,H,y,R(rec[15],100)))


def coverage(data):
    expected={(r,m) for r in (5,6,7) for m in (36,42,43)}
    assert set(tuple(rec[:2]) for rec in data)==expected
    for r,m in expected:
        end=0
        for a,b in sorted(t[13:15] for t in data if t[:2]==[r,m]):
            assert a==end and b>a
            end=b
        assert end==30000


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    with gzip.open(Path(__file__).with_name('joint30.jsonl.gz'),'rt') as f:
        data=list(map(json.loads,f))
    coverage(data)
    stats=list(zip(*(replay(rec) for rec in data)))
    print(len(data),'transfer records; multipliers, signs, coordinates, null and tangent leaves',
          [sum(a) for a in stats[:5]])
    print('minimum margins, floors times 10^6:',[int(min(a)*10**6) for a in stats[5:]])
