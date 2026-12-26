"""56 orbitals, half-degrees 8,9,11. Raw-trace verification. Run with assertions."""
from fractions import Fraction as K
from pathlib import Path
from functools import cache
from math import comb,prod
import gzip,json
from verifytwelve28 import C,Row,one,cap,pd
from verifycov56 import raw as prior,coefficients
from verifyedges30 import parameters,direction,monotone,up
from verifyinner30 import boxes
def raw(caps,top=K(11771,2000),edge=K(543,500),factor=K(1,1)):
    return prior(caps,top,edge,factor)

from math import factorial,isqrt
def grid(s,b):
    return K(isqrt(int(s*b*b))+1,b)

def branches(d,tree):
    j=(8,9,11)
    n=28-d
    P=K(37,100)
    eta=[K(e,1000) for e in [595,560,504]]
    # Entries are (slot, outside count, primitive degree, raising index).
    L=[(i,v,l,(2*k-v-l)//2)for i,k in enumerate(j)for v in range(2*d+1)
       for l in range(v%2,2*k-v+1,2)]
    tests=[];parts=[];initial=[]
    for pos,(i,v,l,r) in enumerate(L):
        if l>1:continue
        tests.append(pos)
        terms=[]
        for h,(s,u,p,a) in enumerate(L):
            if s!=(i+1)%3:continue
            for k,(t,w,q,b) in enumerate(L):
                if t!=(i+2)%3 or v+u+w!=2*d or abs(p-q)!=l:continue
                M=max(p,q)
                assert r+a+b==n-M
                Z=factorial(n-M)//(factorial(r)*factorial(a)*factorial(b))
                gamma=M if l else 1
                if M==2 and l and (u if p==2 else w) in (0,2*d):gamma=1
                ext=K(1)
                if min(v,u,w)>=2:
                    ext={(2,2,2):K(4,3),(2,2,4):K(3,2),(2,3,3):K(4,3)}[tuple(sorted([v,u,w]))]
                sq=Z**2*gamma*ext/(K(285532,483)*C(n-l,r)*C(n-p,a)*C(n-q,b))
                terms.append((h,k,sq))
        bound=1 if l else grid(max(a[2]for a in terms),10000)
        initial.append((0,bound))
        parts.append([(h,k,grid(z,10**14)) for h,k,z in terms])
    assert len(tests)==3*(2*d+1)
    moves=[(a,b,q) for q in [1,2] for a in range(3)for b in range(3)
           if a!=b and (a<2 or (q==2 and b==1))]
    cap=K([0,15522,15114,14351,13432][d],100)
    leaves=0;slack=cap
    def leaf(H,raw,y):
        nonlocal leaves,slack
        off=19+int(d==2)
        assert len(raw)==off+3*len(tests)+40*(d==3) and len(y)==len(L)
        assert all(type(t)is int for t in raw+y) and min(raw[4:])>=0 and min(y)>0
        f=[K(v,10**11) for v in raw]
        cost=sum(f[:3])+2*d*f[3]+sum(f[4:10:2])*P+sum(x*x*z for x,z in zip(eta,f[5:10:2]))
        if d==2:cost+=K(84,5)*P*f[19]
        diag=[]
        for i,v,l,z in L:
            t=n-l-z
            val=f[i]+v*f[3]-z*(t+1)
            beta=C(n,z)/C(28,j[i]) if not l else 0
            if not l:
                val+=beta*(sum(f[4:10:2]) if v in (0,2*d) else f[4+2*i] if v==2 else 0)
                if v in (0,2,2*d):val+=beta*f[5+2*i]
            for fee,(a,c,q) in zip(f[10:19],moves,strict=True):
                ratio=C(j[a],q)*C(28-j[a]+q,q)/(C(j[c]+q,q)*C(28-j[c],q))
                val+=fee*((i==a)*C(z,q)*C(t+q,q)-(i==c)*ratio*C(t,q)*C(z+q,q))/C(n,q)
            if d==2:
                if not l:extra=(v==2)+K(14,5)*beta*(6 if v in (0,4) else 2)
                else:extra=-K(7,20) if v in (0,2) else -K(91,200) if v==1 else 0
                val+=f[19]*extra
            diag.append(val)
        out=[a*b for a,b in zip(diag,y)]
        for ix,(t,(a,b),terms) in enumerate(zip(tests,H,parts,strict=True)):
            high,low,charge=f[off+3*ix:off+3*ix+3]
            out[t]+=y[t]*(high-low+charge)
            cost+=high*b*b-low*a*a-charge*a*b
            for h,k,c in terms:
                rate=c*charge*(a+b)/2
                out[h]-=y[k]*rate
                out[k]-=y[h]*rate
        if d==3:
            # Nine auxiliary products Z_i D_t in row-major order.
            at=off+3*len(tests)
            prices=f[at:at+36]
            tangents=f[at+36:]
            price=sum(tangents)
            def loc(i,u):
                s=7*i+u
                k=tests[s]
                assert L[k]==(i,u,0,j[i]-u//2)
                return k,C(n,j[i]-u//2)/C(28,j[i]),H[s]
            for i in range(3):
                a,b,(x,y0)=loc(i,0)
                for t in range(3):
                    h,e,(w,v)=loc(t,2)
                    z=price*(1 if i==t else -K(26-j[t],26-j[i]))
                    ix=4*(3*i+t)
                    for (u,r,sign),fee in zip(((x,w,-1),(y0,v,-1),(x,v,1),(y0,w,1)),prices[ix:ix+4],strict=True):
                        g=sign*fee
                        z+=g
                        out[a]-=g*r*r*e*b*y[a]
                        out[h]-=g*u*u*b*e*y[h]
                        cost-=g*u*u*b*r*r*e
                    cost+=max(0,-z)
            for p,fee in zip((P/3,K(15,100),K(17,100),P/2),tangents,strict=True):
                slope=(P-p)*(P-3*p)/P
                cost+=fee*(p*(P-p)**2/P-slope*p)
                for i in range(3):
                    a,b,_=loc(i,0)
                    out[a]-=fee*slope*b*y[a]
            for i in range(3):
                a,_,(_,R)=loc(i,4)
                s,t=(i+1)%3,(i+2)%3
                def squared(s,t):
                    r,h,k=j[i]-2,j[s],j[t]-1
                    num=C(n,r)*C(n-r,h)
                    return num**2/(K(285532,483)*C(n,r)*C(n,h)*C(n,k)*loc(s,0)[1]*loc(t,2)[1])
                rate=K(26-j[t],26-j[s])
                assert squared(s,t)==rate**2*squared(t,s)
                weight=price*rate/squared(s,t)
                out[a]+=weight*y[a]
                for h,k,c in parts[7*i+4]:
                    if L[h][2]:
                        assert L[k][2]==L[h][2]
                        out[h]-=weight*R*c*y[k]
                        out[k]-=weight*R*c*y[h]
        assert min(out)>0 and cost<3*cap,(min(out),cost-3*cap)
        leaves+=1;slack=min(slack,cap-cost/3)
    it=iter(tree)
    def visit(H):
        z=next(it,None)
        assert isinstance(z,list) and len(z)==2
        i,t=z
        if type(i) is int:
            assert 0<=i<len(H) and type(t)is int
            a,b=H[i];m=K(t,10000)
            assert a<m<b
            visit(H[:i]+[(a,m)]+H[i+1:])
            visit(H[:i]+[(m,b)]+H[i+1:])
        else:leaf(H,i,t)
    visit(initial)
    assert next(it,it)is it
    return cap,(leaves,len(L),sum(map(len,parts)),slack)

def modes(H,x):
    tau=K(19,21)
    monotone(tau,x)
    assert x==K(543,500) and H==K(11771,2000)
    assert direction(tau,x)<K(3002,10000)
    assert direction(tau,(H+x)/2)<K(724,10000)
    def gap(s,h,two=False):
        t=H+(s-1)*x+h
        v=t+K(s,3)
        cost=K(3*724+3002,10000) if two else K(s*s*3002,10000)
        return 3*t*t/28+3*v*v/56-t-K(s,9)-s*(t+v)/28-(cost-K(s*s,28))/4
    c=gap(3,0)
    a=(gap(4,0)-gap(2,0))/2
    b=(gap(3,1)-gap(3,-1))/2
    d,e=gap(4,0)-a-c,gap(3,1)-b-c
    g=gap(4,1)-c-a-b-d-e
    value=gap(2,0,True)
    slope=(gap(2,1,True)-gap(2,-1,True))/2
    assert min(c,a,b,d,e,g,value,slope)>0
    return value,slope,c,a,b,d,e,g

def head(j,eta,P,H,tau,lp):
    assert len(lp)==7
    v=[i*up(H*direction(tau,H)) for i in range(29)]
    count=0;stats=[]
    for d,row in enumerate(lp):
        if d in (1,2,3,4):
            cap,check=branches(d,row)
            v[28-d]=min(v[28-d],up(cap))
            stats.append(check)
            continue
        assert len(row)==19+(d==2) and all(type(z) is int for z in row)
        n=28-d
        fees=[K(z,10**9) for z in row]
        assert min(fees[4:])>=0
        moves=[(a,b,q) for q in [1,2] for a in range(3) for b in range(3)
               if a!=b and (a<2 or (q==2 and b==1))]
        for i,k in enumerate(j):
            for w in range(2*d+1):
                for b in range(w%2,2*k-w+1,2):
                    z=(2*k-w-b)//2
                    t=n-b-z
                    assert min(t,z)>=0
                    cost=fees[i]+fees[3]*w
                    beta=C(n,z)/C(28,k) if not b else 0
                    if not b:
                        cost+=beta*(sum(fees[4:10:2]) if w in (0,2*d) else fees[4+2*i] if w==2 else 0)
                        if w in (0,2,2*d):cost+=beta*fees[5+2*i]
                    for value,(a,c,q) in zip(fees[10:19],moves,strict=True):
                        r=C(j[a],q)*C(28-j[a]+q,q)/(C(j[c]+q,q)*C(28-j[c],q))
                        cost+=value*((i==a)*C(z,q)*C(t+q,q)-(i==c)*r*C(t,q)*C(z+q,q))/C(n,q)
                    if d==2:
                        if not b:extra=(w==2)+K(14,5)*beta*(6 if w in (0,4) else 2)
                        else:extra=-K(7,20) if w in (0,2) else -K(91,200) if w==1 else 0
                        cost+=fees[19]*extra
                    assert cost>=z*(1+t),(i,w,b,d,cost-z*(1+t))
                    count+=1
        upper=sum(fees[:3])+2*d*fees[3]+P*sum(fees[4:10:2])
        upper+=sum(e*e*f for e,f in zip(eta,fees[5:10:2],strict=True))
        if d==2:upper+=K(84,5)*P*fees[19]
        v[n]=min(v[n],up(upper/3))
    for i in range(27,0,-1):v[i]=min(v[i],v[i+1])
    rates=[]
    for i in range(28):
        rates.append((v[i+1]-v[i],1))
        while len(rates)>1 and rates[-2][0]<rates[-1][0]:
            b,m=rates.pop()
            a,n=rates.pop()
            rates.append(((a*n+b*m)/(n+m),n+m))
    z=[q for q,r in rates for _ in range(r)]
    assert min(z)>=0 and z==sorted(z,reverse=True)
    assert all(sum(z[:i])>=v[i] for i in range(29))
    gap=H-sum(u*u for u in z)
    assert gap>0
    return (count,stats),gap

def bound(tree,lp,w):
    eta=[595,560,504]
    j=(8,9,11)
    H=K(11771,2000)
    P=K(37,100)
    _,cases=parameters(*j,[569273096,*[v*10**6 for v in eta]],w)
    checks,gap=head(j,[K(i,1000) for i in eta],P,H,K(19,21),lp)
    stats=boxes(tree,j,eta,P)
    return stats,checks,gap,cases,coefficients(),modes(H,K(543,500))

def read(row):
    tree,lp,w,den,I,Y=row
    assert len(w)==6 and len(I)==114 and len(Y)==855 and den>0
    assert all(type(i) is int for i in [den,*I,*Y])
    assert all(len(p)==2 and all(type(i) is int and i>0 for i in p) for p in w)
    assert 0<=I[0]<=I[-1]<len(Y) and I==sorted(set(I))
    a=[K(*p) for p in w]
    y=[v if i in I else v*den for i,v in enumerate(Y)]
    g,h=raw(a)
    assert len(y)==len(g),(len(y),len(g))
    pd(y,h)
    V={}
    for r,c in zip(g,y,strict=True):
        for k,u in r.items():V[k]=V.get(k,0)+u*c
    assert len(V)==len(I) and not any(V.values())
    return len(y),len(h),sum(h),len(V),bound(tree,lp,w)

def source():
    with gzip.open(Path(__file__).with_name('sharp56.json.gz')) as f:return json.load(f)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print('direct',read(source()))
