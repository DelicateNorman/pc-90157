"""Independent rational check against the constants of Sections 5 and 6."""
from pathlib import Path
import runpy
from fractions import Fraction as Q
from math import comb as C,isqrt
from itertools import product
root=Path(__file__).resolve().parent
data=runpy.run_path(str(root/'closeparams70.py'))
def sqrt(x):
    assert x>=0
    return Q(1+isqrt(x.numerator*10**32//x.denominator),10**16)
def G(l,r):
    t=1-Q(2,36-r)
    return (1+3*t*l)/(1+(3*l-1)**2/2+9*t*l*l)
def odd(n,l):
    def score(j):
        # Coefficients of (1+q)^j sum_k (−q)^k C(n−j,k)^2.
        a=n-j
        p1=j-a*a
        p3=C(j,3)-a*a*C(j,2)+j*C(a,2)**2-C(a,3)**2
        return p3+l*(p1-Q(n*n,70))
    return max((score(j),j) for j in range(1,n+1,2))
oddvals={n:odd(n,Q(l,6)) for n,l in zip(range(11,40,2),(30,24,49,85,97,85,144,198,228,234,239,335,407,455,479))}
print('odd degree 39',oddvals[39])
assert oddvals[39][0]==Q(1472497,140)
def maximum(H,r,C0,j,omega,tau,p,e,lam,ratio,bmax,divisor):
    # Polynomial M(q) has strictly decreasing second derivative, so only one positive critical point.
    a=4*tau*tau/lam
    b=omega*sqrt(H)
    d2=a*j*j; d1=2*a*b*j; d0=2*j+a*(b*b+C(p+4,2)*e*e)
    d0-=4*a*ratio*H*(1-omega/divisor)
    d2+=4*a*ratio
    c4=-r*r*d2;c3=-r*r*d1;c2=r*r*(H*d2-d0)-2*r*C0
    c1=r*r*H*d1+4*r*tau*b*bmax;c0=r*r*H*d0
    assert c4<0 and c3<0 and c1>0
    def val(q):return (((c4*q+c3)*q+c2)*q+c1)*q+c0
    def der(q):return ((4*c4*q+3*c3)*q+2*c2)*q+c1
    lo,hi=Q(0),Q(31,10)
    assert der(hi)<0
    for _ in range(45):
        mid=(lo+hi)/2
        if der(mid)>0:lo=mid
        else:hi=mid
    assert 12*c4*lo**2+6*c3*lo+2*c2<0
    return val(lo)+der(lo)*(hi-lo)
def square(row,tr,record):
    unit=1000 if row in (12,17,22,23,24,26,27,28,29,30,31) else 100
    l=Q(record[0],unit); target=Q(record[1],10 if row not in (12,17,22,23,24,26,27,28,29,30,31) else 1000)
    lam=Q(34 if row in (22,23) else 31,100) if row in (12,17,22,23,24,26,27,28,29,30,31) else Q(1,4)
    rr,tt,bb=[list(map(lambda v: Q(v,10000),record[2][a:a+3])) for a in (0,3,6)]
    W,U=[[Q(x,1000) for x in seq]for seq in data['ceilings'][row]]
    p=[2*t for t in tr];e=G(l,min(tr));j=Q(34,35);omega=sqrt(e*(e-Q(1,35)))
    delta=sum(U)-3*l
    assert delta>=0 and min(U)>2*delta and 70*e>2
    test=[]
    for i in range(3):
        s,t=sorted(set(range(3))-{i})
        a,b=p[s],p[t];n=a+b;N=C(n,2)
        u=Q(b-3,n-6)
        def avg(degree):return u*Q(C(a-degree,4-degree),C(n-2*degree,4-degree))+(1-u)*Q(C(b-degree,4-degree),C(n-2*degree,4-degree))
        tau=avg(2)
        v=(u*C(a-1,3)-(1-u)*C(b-1,3))/(3*tau*C(n-2,3))+Q(b-1,n-2)
        T=v*C(a,2)+(1-v)*C(b,2)
        xh=v*U[s]+(1-v)*U[t];xl=xh-(max(v,1-v) if row in (12,17,22,23,24,26,27,28,29,30,31) else 1)*delta
        d0=1+U[i]-delta-p[i]*e
        cm=(T-xh)/N;cp=(T-xl)/(N-W[i])
        assert 0<d0<W[i]<N and 0<cm<cp<xl/W[i]
        H=Q((tr[i]+2)*(34-tr[i]),35)
        A=avg(0)+tau*((6-2*j)*cp-6*T/N);B=2*j*tau
        C0=A+B*xl/W[i]
        assert C0>0
        li=Q((47,47,32)[i],100) if row==30 else Q(1,2) if row==31 else Q((50,50,25)[i],100) if row in (27,28) else Q(34,100) if row in (26,29) else lam
        M=maximum(H,rr[i],C0,j,omega,tau,p[i],e,li,d0/(N-d0) if row in (23,26,27,28,29,30,31) else 0,xh/d0-cm if row in (23,26,27,28,29,30,31) else 0,2 if row>=26 else 1)
        test.append((s,t,u,v,T,N,H,A,B,M,d0,cm,tau))
    def point(y,z):
        rem=[]
        for i in range(3):
            F=(p[i]*e-z[i])*(z[i]+(70-p[i])*e-2)
            a=y[i]**2+y[i]*(z[i]-1-2*e)
            b=a-F/4-(y[i]+z[i]/2-tt[i])**2-2*omega*sqrt((U[i]-delta)*delta)
            assert b>0
            rem.append(b)
        total=0
        for i,(s,t,u,v,T,N,H,A,B,M,d0,cm,tau) in enumerate(test):
            d=1+y[i]-z[i];x=v*y[s]+(1-v)*y[t]
            E0=0 if row in (23,26,27,28,29,30,31) else 2*tau*omega*H
            if row in (12,17,22,23,24,26,27,28,29,30,31):E0*=x-cm*d
            else:E0*=sqrt(W[i]/d0)*(x-cm*d0)
            part=2*rr[i]*(u*rem[s]+(1-u)*rem[t]-H*(A*d+B*x)-E0)-M*d
            part+=(Q((47,47,32)[i],100) if row==30 else Q(1,2) if row==31 else Q((50,50,25)[i],100) if row in (27,28) else Q(34,100) if row in (26,29) else lam)*(2*bb[i]*(x-T*d/N)-bb[i]**2*d)*(N/(N-d0) if row in (12,17,22,23,24,26,27,28,29,30,31) else 1)
            total+=part*((10,10,19)[i] if row==30 else 1 if row==31 else (1,2,5)[i] if row==28 else (2,3,8)[i] if row in (27,29) else (1,2,6)[i] if row==26 else (4,7,21)[i] if row==22 else 1+(i==2)*(4 if row in (17,23) else 1))
        return total
    best=min(point([b-delta*(i==a) for i,b in enumerate(U)],[p[i]*e-(70*e-2)*(i==k) for i in range(3)]) for a,k in product(range(4),range(3)))
    print('square',row,float(l),float(best),'margin',float(best-target))
    assert best>target
for i,tr in enumerate(data['triples']):
    for f in data['floors'][i]:square(i,tr,f)
def moment(i,tr,pa):
    n,cap,mix,(a,c),_=pa
    K=Q(n,100);c=Q(c,100);R=cap[4];h=Q(11,100);X=Q(data['thresholds'][i][2],100)
    L=69*h*h+Q(2*max(tr)-1,3)*(Q(1,3)-2*h)
    for j in range(3):
        p=2*tr[j]
        assert cap[j]*oddvals[p+1][0] <mix[j]**2
        assert Q(65+p,67)==(1-Q((p-1)*(p-2),66*67))/(1-Q(p-2,66))
    A=a+c*R
    t0=Q((1000*(K*A-2*L*R))//(A+Q(4,9)*R),1000)
    assert X<t0<K and (2*L+4*t0/9)*R<=(K-t0)*A
    def check(lo,hi):
        # No interval is dropped. Sign of R-rho may be negative.
        w0=(lo-h)**2; w1=(hi-h)**2
        r0=w0*(K-hi);r1=w1*(K-lo)
        glo=G(hi,min(tr));ghi=G(lo,min(tr))
        Amax=2*(ghi-Q(1,35))*w1*w1
        Blo=(4*glo*w0+2*L+4*(K+X-hi)/9)/(hi-X)
        Bhi=(4*ghi*w1+2*L+4*(K+X-lo)/9)/(lo-X)
        upper=Amax+max((R-r0)*Bhi,(R-r0)*Blo)
        if Amax<a+c*r0 and upper<A:return (1,int(r0>R),min(a+c*r0-Amax,A-upper))
        assert hi-lo>Q(1,1000000)
        left=check(lo,(hi+lo)/2);right=check((hi+lo)/2,hi)
        return (left[0]+right[0],left[1]+right[1],min(left[2],right[2]))
    cells,reversed_count,margin=check(t0,K)
    skips=sum((K-Q(k+1,1000))*(Q(k,1000)-h)**2>R for k in range(int(1000*t0),int(1000*K)))
    print('moment',i,'subintervals',cells,'above cap',reversed_count,'minimum margin',float(margin),'direct skips',skips)
for i,pa in enumerate(data['params']):
    if pa:moment(i,data['triples'][i],pa)
