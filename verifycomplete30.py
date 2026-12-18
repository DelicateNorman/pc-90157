"""All even cuts for 30 fermions: weighted overlap and trace certificates."""
from fractions import Fraction as F
from itertools import product
from functools import cache
from math import comb, comb as choose
from pathlib import Path
import gzip
import json
from verifyedges30 import parameters, pd, direction, monotone
from verifyinner30 import line, positive
from verifypurity30 import system, up
from verifyjoint30 import direction_pair

K=Q=F
I=range(3)
INTERVALS={m:([0,80,260,800,1000,30000] if m<=39 else [0,80,260,800,30000]) for m in range(37,42)}


def node(L,R,data,K,P):
    assert len(data)==16 and all(type(v)==int for v in data)
    a,b,c,q,beta=data[:3],data[3:6],data[6:9],data[9:15],data[15]
    assert min(a)>0 and beta>=0 and R[3]-L[3]<=1
    def test(level,x):
        M=[[Q(0)]*6 for _ in range(6)]
        for i,k in enumerate(K):
            M[i][i]=M[i+3][i+3]=Q(2*a[i]*comb(sum(K)-k,level),comb(k,level))
            j,l=(i+1)%3,(i+2)%3
            M[j][l]=M[l][j]=Q(b[i])
            M[3+j][3+l]=M[3+l][3+j]=Q(-b[i])
            M[j][3+l]=M[3+l][j]=M[3+j][l]=M[l][3+j]=Q(c[i])
        if level==1:
            h=[(sum(K)-k)*v/18 for k,v in zip(K,(x[0],x[1],6*x[2]))]+[0]*3
            for i in range(6):
                for j in range(6):
                    M[i][j]+=q[i]*h[j]+h[i]*q[j]
        positive(M)
    test(2,None)
    for x in product(*zip(L[:3],R[:3])):test(1,x)
    for t in (L[3],R[3]):
        u,v=2*t/(1+t*t),(1-t*t)/(1+t*t)
        lin=[u*b[i]+v*c[i] for i in I]
        assert sum(max(z*m,z*n) for z,m,n in zip(lin,L,R))<0
        for w in product(range(3),repeat=3):
            x=[(L[i],(L[i]+R[i])/2,R[i])[w[i]] for i in I]
            y=[(L[i]**2,L[i]*R[i],R[i]**2)[w[i]] for i in I]
            z=sum(a[i]*(1-y[i])+lin[i]*x[i]-b[i]*x[i-1]*x[i-2] for i in I)
            assert z+beta*(sum(y)+5*y[2]-P)<0


def boxes(tree,K,ETA,P):
    m=sum(K)
    g=[Q(k-2,m-k-2) for k in K]
    assert sum(g[i]*g[i-1] for i in I)<1
    it=iter(tree)
    stats=[0,0]
    def visit(L,R):
        entry=next(it)
        if entry is None:
            assert R[0]**2+R[1]**2+6*R[2]**2<P
            stats[0]+=1
        elif type(entry)==int:
            assert 0<=entry<=3
            i=entry
            m=(L[i]+R[i])/2
            visit(L,R[:i]+[m]+R[i+1:])
            visit(L[:i]+[m]+L[i+1:],R)
        else:
            node(L,R,entry,K,P)
            stats[1]+=1
    visit([Q(0)]*3+[Q(-1)],[Q(x,1000) for x in ETA]+[Q(1)])
    assert next(it,it) is it
    return tuple(stats)

@cache
def leaves(ks,eta,P,raw):
    return boxes(json.loads(raw),ks,eta,P)


def partial(ks,P,d,l,rho):
    m=sum(ks); n=m-d
    assert len(l)==9 and all(type(v) is int for v in l)
    a,b,c,t,z,e,f,h,k=[F(v,10**8) for v in l]
    assert min(z,e,f,h,k)>=0
    ratio=[F(q*(m+1-q),(ks[2]+1)*(m-ks[2])) for q in ks[:2]]
    count=0
    for i,q in enumerate(ks):
        for w in range(2*max(q-n,0),2*min(q,d)+1):
            u=F(2*q-w,2)
            top=u*(n+1-u)/n
            def cost(g):
                v=(a,b,c)[i]+w*t
                if i<2:return v+(e,f)[i]*g
                return v+w*z-(ratio[0]*e+ratio[1]*f)*(g+1-2*u/n)
            # Affine on the whole off-line range; there need not be
            # any off-line component at a boundary.
            low=max(0,2*u/n-1)
            high=top-(F(1,2)+F(1,4*n) if w%2 else 1)
            if low<=high:
                assert low<=cost(low) and high<=cost(high)
            if not w%2:
                price=h*int(w in (0,2*d) or (i==2 and w==2))
                price+=k*int(w in (0,2*d) or (i==2 and w==2*d-2))
                price*=F(choose(n,int(u)),choose(m,q))*(6 if i==2 else 1)
                assert top<=cost(top)+price
            count+=1
    limit=F(2*d*ks[2],m)+2*up(F(d*n,2*m)*rho)
    return F(n,3)*(a+b+c+2*d*t+z*limit+P*(h+k)),count

def head(ks,P,H,tau,lp,rho):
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
        s,a=partial(ks,P,d,l,rho)
        if up(s)<v[n]:
            v[n]=up(s)
            b=F(n*l[4],3*10**8)/v[n]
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
    assert r==7 and m in INTERVALS
    ks=(r,15-r,m-15)
    s,*eta=[(t+999999)//1000000 for t in v]
    P=F(p,100)
    empty,n=leaves(ks,tuple(eta),P,json.dumps(tree))
    H=F(hu,10000)
    tau=1-F(2,m-r+1)
    assert F(4,5)<tau<1 and H>x>1
    monotone(tau,x)
    cnt,margin=head(ks,P,H,tau,lp,rho)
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
    with gzip.open(Path(__file__).with_name('complete30.jsonl.gz'),'rt') as f:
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
