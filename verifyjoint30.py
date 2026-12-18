"""Coupled occupations for all prefix lengths: raw trace verification."""
from fractions import Fraction as F
from math import comb as choose
from pathlib import Path
import gzip
import json
from verifyedges30 import parameters, pd, direction, monotone
from verifyinner30 import line
from verifypurity30 import system, up, leaves

K=F
INTERVALS={
    36:[0,20,40,60,80,100,125,160,225,350,800,30000],
    42:[0,35,70,100,130,160,200,260,340,500,800,30000],
    43:[0,50,110,190,330,550,800,30000],
}


def partial(ks,eta,P,d,l,rho):
    m=sum(ks); n=m-d
    assert len(l)==11 and all(type(v) is int for v in l)
    charges=[F(v,10**7) for v in l]
    b=charges[:3];t=charges[3]
    z=charges[4:7];w=charges[7:10];z2=charges[10]
    assert min(z+w+[z2])>=0
    count=0
    for i,k in enumerate(ks):
        for j in range(2*max(k-n,0),2*min(k,d)+1):
            q=F(2*k-j,2)
            top=q*(n+1-q)/n
            bound=b[i]+j*t+(j*z2 if i==2 else 0)
            if j%2:
                assert top-F(1,2)-F(1,4*n)<=bound
            else:
                assert top-1<=bound
                cost=sum(z) if j in (0,2*d) else z[i] if j==2 else 0
                if j in (0,2,2*d):cost+=w[i]
                assert top<=bound+cost*F(choose(n,int(q)),choose(m,k))
            count+=1
    limit=F(2*d*ks[2],m)+2*up(F(d*n,2*m)*rho)
    return F(n,3)*(z2*limit+sum(b)+2*d*t+P*sum(z)+sum(v*v*h for h,v in zip(w,eta))),count


def direction_pair(y,tau,h):
    def val(p):
        den=tau+(1-tau)*p
        return p*(1-p)/den, ((1-2*p)*den-p*(1-p)*(1-tau))/den**2
    q,q1=val(y)
    z,z1=val((1-y)/2)
    Q=q+2*z
    A=h*(1+3*tau*h)
    B=1+tau*(6*h-1)
    C=(3*h-1)**2
    M=up(A*Q/(B*Q+C))
    slope=A*C*(z1-q1)/(2*M*(B*Q+C)**2)
    assert 0<Q<1 and slope>=0
    return M,slope


def head(ks,eta,P,H,tau,lp,rho):
    m=sum(ks)
    assert len(lp)==m and H>=2 and F(4,5)<tau<1
    v=[F(0)]*(m+1)
    beta=v.copy()
    D=v.copy()
    checks=0
    for d,l in enumerate(lp):
        n=m-d
        D[n]=up(F(n*d,2*m)*rho)
        y=max(F(1,3),F(ks[2],m)-D[n]/n)
        M,b=direction_pair(y,tau,H)
        assert y<1
        v[n]=n*M
        s,a=partial(ks,eta,P,d,l,rho)
        if up(s)<v[n]:
            v[n]=up(s)
            b=F(n*l[-1],3*10**7)/v[n]
        beta[n]=F(int(b*10**8),10**8)
        checks+=a
    raw=v.copy()
    for i in range(m-1,0,-1):v[i]=min(v[i],v[i+1])
    hull=[]
    for i,y in enumerate(v):
        while len(hull)>1:
            a,b=hull[-2:]
            if (v[b]-v[a])*(i-b)>=(y-v[b])*(b-a):break
            hull.pop()
        hull.append(i)
    rates=[]
    for a,b in zip(hull,hull[1:]):rates.extend([(v[b]-v[a])/(b-a)]*(b-a))
    assert len(rates)==m and min(rates)>=0 and rates==sorted(rates,reverse=True)
    assert all(sum(rates[:i])>=v[i] for i in range(m+1))
    costs=[F(0)]*m
    bound=0
    for n in range(1,m+1):
        h=rates[n-1]-(rates[n] if n<m else 0)
        bound+=h*(raw[n]-D[n]*beta[n])
        for i in range(n):costs[i]+=h*beta[n]
    mean=sum(costs)/m
    bound+=up(rho*sum((t-mean)**2 for t in costs)/2)
    margin=H-min(bound,sum(t*t for t in rates))
    assert margin>0,(ks,float(margin))
    return checks,margin

def mean(r,m,v,hu,p,lp,lines,tree,rho,x):
    assert r in (6,7) and m in INTERVALS
    ks=(r,15-r,m-15)
    s,*eta=[(t+999999)//1000000 for t in v]
    P=F(p,100)
    empty,n=leaves(ks,tuple(eta),P,json.dumps(tree))
    H=F(hu,10000)
    tau=1-F(2,m-r+1)
    assert F(4,5)<tau<1 and H>x>1
    monotone(tau,x)
    cnt,margin=head(ks,[F(t,1000) for t in eta],P,H,tau,lp,rho)
    tail=[]
    for u,ys in zip(range(2,61),lines,strict=True):
        d=H if u<60 else x
        e=direction(tau,d)+(u-1)*direction(tau,x)
        a,b=zip(*(line(m,k,e,y) for k,y in zip(ks,ys,strict=True)))
        gap=d+(u-1)*x-(sum(a)+2*u*max(b))/3
        assert gap>0
        tail.append(gap)
    return empty,n,cnt,margin,min(tail)


def points():
    return [(r,m) for m in INTERVALS for r in (5,6,7)]


def check(rec):
    r,m,e,v,w,hu,p,lp,lines,d,piv,Y,tree,a,b,xi=rec
    assert 0<=a<b<=30000 and all(type(t) is int for t in (a,b,xi))
    x=F(xi,100)
    assert (r,m) in points()
    assert all(type(t) is int for t in [r,m,e,hu,p,d,*piv,*Y]) and d>0
    assert piv==sorted(set(piv)) and 0<=min(piv) and max(piv)<len(Y)
    y=[x if i in piv else x*d for i,x in enumerate(Y)]
    caps,_=parameters(r,15-r,m-15,v,w)
    if hu:
        assert 0<p<300 and len(lines)==59 and all(type(x) is int for g in lines for line in g for x in line)
        stats=mean(r,m,v,hu,p,lp,lines,tree,F(b,1000),x)
    else:
        assert hu==p==xi==0 and lp==lines==tree==[]
        stats=(0,0,0,K(1),K(1))
    rows,sizes=system(r,m,K(e,10),caps,hu,x,K(a,1000))
    pd(y,sizes)
    val={}
    for a,c in zip(rows,y,strict=True):
        for i,t in a.items():val[i]=val.get(i,0)+t*c
    assert not any(val.values()),(r,m,[t for t,v in val.items() if v][:4])
    assert len(val)==len(piv)
    return len(rows),sum(sizes),len(val),*stats


def records():
    with gzip.open(Path(__file__).with_name('joint30.jsonl.gz'),'rt') as f:
        return [json.loads(s) for s in f]


def cover(data):
    expected=[]
    for r,m in points():
        cuts=INTERVALS[m] if r==7 else [0,30000]
        expected.extend((r,m,x,y) for x,y in zip(cuts,cuts[1:]))
    assert [(t[0],t[1],*t[13:15]) for t in data]==expected


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    data=records()
    cover(data)
    stats=[check(rec) for rec in data]
    print('records',len(data),'multipliers, signs, cancellations, null, tangent, sector tests',
          [sum(a) for a in list(zip(*stats))[:6]])
    print('minimum margins, floors times 10^6:',
          [min(a)*10**6//1 for a in list(zip(*stats))[6:]])
