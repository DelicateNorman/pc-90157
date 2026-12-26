"""Rational vertex and interval verification for the fourth projections."""
from fractions import Fraction as F
from math import comb as C,isqrt
from itertools import product
from closeparams70 import triples,thresholds,params,floors as prices,ranges as branches,ceilings
def factors(a,b):
 n=a+b
 u=F(b-3,n-6)
 c=lambda s,j,r:F(C(s-j,r-j),C(n-2*j,r-j))
 tau=u*c(a,2,4)+(1-u)*c(b,2,4)
 k=(u*c(a,1,4)-(1-u)*c(b,1,4))/(3*tau)
 v=(k*(n-2)+b-1)/(n-2)
 T=v*C(a,2)+(1-v)*C(b,2)
 N=C(n,2)
 sig=u*c(a,0,4)+(1-u)*c(b,0,4)-6*tau*T/N
 return u,tau,k,v,T,N,sig
def root(x,up=True):
    assert x>=0
    scale=10**8
    return F(isqrt(x.numerator*scale**2//x.denominator)+int(up),scale)
def direction(i,t):
    r=1-F(2,36-min(triples[i]))
    return (F(1,3)+r*t)/(F(1,2)-t+(F(3,2)+3*r)*t*t)
def fourth(i,num,inc=0):
    if i in (12,17,22,23,24,26,27,28,29,30,31):return fourth12(i,num,inc)
    lower,goal,data=prices[i][num]
    assert lower==branches[i][num][0]
    l=F(lower,100)
    e=direction(i,l)
    om=root(e*(e-F(1,35)))
    g=F(34,35)
    p=[2*k for k in triples[i]]
    W,U=[[F(z,1000)for z in seq]for seq in ceilings[i]]
    ylow=[u+3*l-sum(U)for u in U]
    assert min(ylow)>0 and all(u/2<q<=u for q,u in zip(ylow,U))
    alpha=[F(z,10000)for z in data[:3]]
    t=[F(z,10000)for z in data[3:6]]
    beta=[F(z,10000)for z in data[6:]]
    assert min(alpha+beta)>0
    def vertices(z):
        for h in range(4):
            y=[u-(sum(U)-3*l)*(a==h) for a,u in enumerate(U)]
            V=[2*y[a]*t[a]+t[a]*z[a]-t[a]**2-y[a]*(1+2*e)
               -z[a]*(2*p[a]*e+2-70*e)/4+p[a]*e*(2-(70-p[a])*e)/4
               -2*om*root(ylow[a]*(U[a]-ylow[a])) for a in range(3)]
            assert min(V)>0
            yield y,z,V
    pts=[entry for h in range(3)for entry in vertices([a*e-(70*e-2)*(k==h) for k,a in enumerate(p)])]
    vals=[F(0)]*12
    for a in range(3):
        s,b=[k for k in range(3) if k!=a]
        u,tau,k,v,T,N,sig=factors(p[s],p[b])
        assert 0<u<1 and 0<v<1 and tau>0
        H=F((p[a]//2+2)*(34-p[a]//2),35)
        assert 0<H<=F(324,35)<F(31,10)**2
        x0=v*ylow[s]+(1-v)*ylow[b]
        x1=v*U[s]+(1-v)*U[b]
        d0=1+ylow[a]-p[a]*e
        c0=(T-x1)/N;c1=(T-x0)/(N-W[a])
        assert 0<d0<W[a]<N and 0<c0<c1<x0/W[a]
        A=sig+(6-2*g)*tau*c1
        B=2*tau*g
        L=A+B*x0/W[a]
        assert L>0
        r=alpha[a]
        def D(q):
            return 2*g+16*tau*tau*((g*q+om*root(H))**2+C(p[a]+4,2)*e*e)
        loss=max(max(0,H-F(k,1000)**2)*r*r*D(F(k+1,1000))-2*r*F(k,1000)**2*L for k in range(3100))
        for m,(y,z,V) in enumerate(pts):
            x=v*y[s]+(1-v)*y[b];d=1+y[a]-z[a]
            err=2*tau*om*root(W[a])*H*(x/root(d0,False)-c0*root(d0,False))
            cap=2*r*(u*V[s]+(1-u)*V[b]-H*(A*d+B*x)-err)-loss*d
            cap+=(2*beta[a]*(x-T*d/N)-beta[a]**2*d)/4
            vals[m]+=cap*((10,10,19)[a] if i==30 else 1 if i==31 else (1,2,5)[a] if i==28 else (2,3,8)[a] if i in (27,29) else (1,2,6)[a] if i==26 else (4,7,21)[a] if i==22 else 1+(a==2)*(4 if i in (17,23) else 1))
    assert min(vals)>F(goal+inc,10),(i,num,float(min(vals)))
    return min(vals)


def purity(n):
    rate=F({11:30,13:24,15:49,17:85,19:97,21:85,23:144,25:198,27:228,29:234,31:239,33:335,35:407,37:455,39:479}[n],6)
    tests=[]
    for j in range(1,n+1,2):
        b=[]
        for r in range(4):
            y=C(n-j,r)*C(n-j+r,r)
            b.append((-1)**r*(y-sum((-1)**i*C(n-i,r-i)*b[i]for i in range(r))))
        tests.append(b[3]+rate*(b[1]-F(n*n,70)))
    return max(tests)

def scalar(i,w):
    if i in (12,17,22,23,24,26,27,28,29,30,31):return scalar12(i,w)
    if not params[i]:
        assert not prices[i] and branches[i]==[(0,thresholds[i][2])]
        return
    from verifyclose70 import modes
    H=sum(F(k*(36-k),105)for k in triples[i])-F(thresholds[i][1],1000)
    x=F(thresholds[i][2],100)
    K,lim,m,(a,c),par=params[i]
    K=F(K,100)
    c=F(c,100)
    assert min(a,c)>0 and 0<H<K and len(par)==8 and min(lim+m+par)>0
    for degree,b,maxmix in zip(triples[i],lim[:3],m,strict=True):
        p=2*degree
        assert purity(p+1)*b<maxmix*maxmix
        for j in range(4):
            assert (3-j)*(68-p-j)<=66-p+F(2,67-p)*C(3-j,2)*C(69-p-j,2)
    if prices[i]:assert all(F(*r)<=F(q,1000) for r,q in zip(w,sum(ceilings[i],[]),strict=True))
    assert len(prices[i])+1==len(branches[i]) and branches[i][-1]==(0,thresholds[i][2])
    cuts=[F(u,100) if u else H for u,_ in branches[i]]
    assert cuts==sorted(set(cuts))
    for t,(_,z) in zip(cuts,branches[i]):
        modes(t,F(z,100),1-F(2,36-min(triples[i])))
    h=F(11,100)
    L=69*h*h+F(2*max(triples[i])-1,3)*(F(1,3)-2*h)
    r=lim[4]
    cut=int(1000*(K*(a+c*r)-2*L*r)/(a+c*r+F(4,9)*r))
    t0=F(cut,1000)
    assert x<t0<K and (2*L+4*t0/9)*r<=(K-t0)*(a+c*r)
    for k in range(cut,round(K*1000)):
        t=F(k,1000);u=t+F(1,1000)
        g=direction(i,t)
        assert g>F(1,35)
        v=(u-h)**2
        low=(K-u)*(t-h)**2
        if low>r:continue  # no feasible moment
        A=2*(g-F(1,35))*v*v
        B=(4*g*v+2*L+F(4,9)*(K+x-t))/(t-x)
        assert A<a+c*low and A+B*(r-low)<a+c*r,(k,A,B)
    for j in range(len(prices[i])):print('floor',i,j,float(fourth(i,j)))


def fourth12(i,num,inc=0):
    lower,goal,data=prices[i][num]
    assert lower==branches[i][num][0]
    l=F(lower,1000)
    e=direction(i,l)
    om=root(e*(e-F(1,35)))
    g=F(34,35)
    p=[2*k for k in triples[i]]
    W,U=[[F(z,1000)for z in seq]for seq in ceilings[i]]
    ylow=[u+3*l-sum(U)for u in U]
    assert min(ylow)>0 and all(u/2<q<=u for q,u in zip(ylow,U))
    alpha=[F(z,10000)for z in data[:3]]
    t=[F(z,10000)for z in data[3:6]]
    beta=[F(z,10000)for z in data[6:]]
    assert min(alpha+beta)>0
    def vertices(z):
        for h in range(4):
            y=[u-(sum(U)-3*l)*(a==h) for a,u in enumerate(U)]
            V=[2*y[a]*t[a]+t[a]*z[a]-t[a]**2-y[a]*(1+2*e)
               -z[a]*(2*p[a]*e+2-70*e)/4+p[a]*e*(2-(70-p[a])*e)/4
               -2*om*root(ylow[a]*(U[a]-ylow[a])) for a in range(3)]
            assert min(V)>0
            yield y,z,V
    pts=[entry for h in range(3)for entry in vertices([a*e-(70*e-2)*(k==h) for k,a in enumerate(p)])]
    vals=[F(0)]*12
    for a in range(3):
        s,b=[k for k in range(3) if k!=a]
        u,tau,k,v,T,N,sig=factors(p[s],p[b])
        assert 0<u<1 and 0<v<1 and tau>0
        H=F((p[a]//2+2)*(34-p[a]//2),35)
        assert 0<H<=F(324,35)<F(31,10)**2
        x0=v*U[s]+(1-v)*U[b]-max(v,1-v)*(sum(U)-3*l)
        x1=v*U[s]+(1-v)*U[b]
        d0=1+ylow[a]-p[a]*e
        c0=(T-x1)/N;c1=(T-x0)/(N-W[a])
        assert 0<d0<W[a]<N and 0<c0<c1<x0/W[a]
        A=sig+(6-2*g)*tau*c1
        B=2*tau*g
        L=A+B*x0/W[a]
        assert L>0
        r=alpha[a]
        if i in (23,26,27,28,29,30,31):
            grid=16000 if i==30 else 4000 if i>=26 else 2000
            hroot=root(H)
            factor=4*d0/(N-d0)
            def D(q):
                sub=factor*(H-q*q-om*H/(2 if i>=26 else 1))
                return 2*g+F(400,(47,47,32)[a] if i==30 else 50 if i==31 else (50,50,25)[a] if i in (27,28) else 34)*tau*tau*((g*q+om*hroot)**2+C(p[a]+4,2)*e*e-sub)
            assert D(0)>0
            slope=4*r*tau*om*(x1/d0-c0)*hroot
            assert slope>0
            def major(k):
                lo,hi=F(k,grid),F(k+1,grid)
                return max(0,H-lo*lo)*r*r*D(hi)-2*r*lo*lo*L+slope*hi
            loss=max(map(major,range(31*grid//10)))
        else:
            def D(q):
                return 2*g+F(400,(47,47,32)[a] if i==30 else 50 if i==31 else (25 if a==2 else 50) if i in (27,28) else 34 if i in (22,23,26,29) else 31)*tau*tau*((g*q+om*root(H))**2+C(p[a]+4,2)*e*e)
            grid=2000 if i==22 else 1000
            loss=max(max(0,H-F(k,grid)**2)*r*r*D(F(k+1,grid))-2*r*F(k,grid)**2*L for k in range(31*grid//10))
        for m,(y,z,V) in enumerate(pts):
            x=v*y[s]+(1-v)*y[b];d=1+y[a]-z[a]
            err=0 if i in (23,26,27,28,29,30,31) else 2*tau*om*H*(x-c0*d)
            cap=2*r*(u*V[s]+(1-u)*V[b]-H*(A*d+B*x)-err)-loss*d
            cap+=(2*beta[a]*(x-T*d/N)-beta[a]**2*d)*F((47,47,32)[a] if i==30 else 50 if i==31 else (25 if a==2 else 50) if i in (27,28) else 34 if i in (22,23,26,29) else 31,100)*N/(N-d0)
            vals[m]+=cap*((10,10,19)[a] if i==30 else 1 if i==31 else (1,2,5)[a] if i==28 else (2,3,8)[a] if i in (27,29) else (1,2,6)[a] if i==26 else (4,7,21)[a] if i==22 else 1+(a==2)*(4 if i in (17,23) else 1))
    assert min(vals)>F(goal+inc,1000),(i,num,float(min(vals)))
    return min(vals)


def scalar12(i,w):
    if not params[i]:
        assert not prices[i] and branches[i]==[(0,thresholds[i][2])]
        return
    from verifyclose70 import modes
    H=sum(F(k*(36-k),105)for k in triples[i])-F(thresholds[i][1],1000)
    x=F(thresholds[i][2],100)
    K,lim,m,(a,c),par=params[i]
    K=F(K,100)
    c=F(c,100)
    assert min(a,c)>0 and 0<H<K and len(par)==8 and min(lim+m+par)>0
    for degree,b,maxmix in zip(triples[i],lim[:3],m,strict=True):
        p=2*degree
        assert purity(p+1)*b<maxmix*maxmix
        for j in range(4):
            assert (3-j)*(68-p-j)<=66-p+F(2,67-p)*C(3-j,2)*C(69-p-j,2)
    if prices[i]:assert all(F(*r)<=F(q,1000) for r,q in zip(w,sum(ceilings[i],[]),strict=True))
    assert len(prices[i])+1==len(branches[i]) and branches[i][-1]==(0,thresholds[i][2])
    cuts=[F(u,1000) if u else H for u,_ in branches[i]]
    assert cuts==sorted(set(cuts))
    for t,(_,z) in zip(cuts,branches[i]):
        modes(t,F(z,100),1-F(2,36-min(triples[i])))
    h=F(11,100)
    L=69*h*h+F(2*max(triples[i])-1,3)*(F(1,3)-2*h)
    r=lim[4]
    cut=int(1000*(K*(a+c*r)-2*L*r)/(a+c*r+F(4,9)*r))
    t0=F(cut,1000)
    assert x<t0<K and (2*L+4*t0/9)*r<=(K-t0)*(a+c*r)
    for k in range(cut,round(K*1000)):
        t=F(k,1000);u=t+F(1,1000)
        g=direction(i,t)
        assert g>F(1,35)
        v=(u-h)**2
        low=(K-u)*(t-h)**2
        if low>r:continue  # no feasible moment
        A=2*(g-F(1,35))*v*v
        B=(4*g*v+2*L+F(4,9)*(K+x-t))/(t-x)
        assert A<a+c*low and A+B*(r-low)<a+c*r,(k,A,B)
    for j in range(len(prices[i])):print('floor',i,j,float(fourth12(i,j)))



if __name__=="__main__":
    from verifyclose70 import source
    for i,(_,_,_,w,_) in enumerate(source()):
        if i<30:continue
        scalar(i,w)
        print("checked",i,flush=True)
