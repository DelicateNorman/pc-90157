from closeparams70 import *
from fractions import Fraction as F
from decimal import Decimal as D,getcontext
from math import comb,factorial,prod
from itertools import permutations
import random,ast
from verifycostlast70 import factors,purity
from replaycostlast70 import odd
from verifyclose70 import source
rng=random.Random(68024152)
getcontext().prec=85
def sweep(i):
    j=triples[i]
    f=prod(F(factorial(35-z),factorial(z)) for z in j)/factorial(35)
    for a,b,c in permutations(j):
        assert f==F(comb(35,a)*comb(35-a,b)**2,comb(35,b)*comb(35,c))
    if not params[i]:
        print('direct',i,f)
        return
    K,cap,m,(A,c),test=params[i]
    P,b,x=thresholds[i]
    H=sum(F(t*(36-t),105) for t in j)-F(b,1000)
    assert K-1<=100*H<K
    K=D(K)/100;L=D(69)*D('.11')**2+D(max(j)*2-1)/3*(D(1)/3-D('.22'))
    a=1-D(2)/(36-min(j))
    x=D(x)/100;R=D(cap[4]);c=D(c)/100
    lo=((K*(A+c*R)-2*L*R)*1000//(A+c*R+4*R/9))/1000
    def scalar(t):
        w=(t-D('.11'))**2
        rho=(K-t)*w
        G=(1+3*a*t)/(D('1.5')-3*t+(D('4.5')+9*a)*t*t)
        m=2*(G-1/D(35))*w*w
        return [A+c*r-m-(4*G*w+2*L+4*(K+x-t)/9)*(r-rho)/(t-x) for r in [rho,R]]
    margin=min(min(scalar(lo+(K-lo)*t/12000))for t in range(12001))
    print('85 digits',i,f,lo,margin);assert margin>0
def test(i,l,Y,z,o):
    j=triples[i];p=[2*a for a in j]
    e=(1/3+(1-2/(36-min(j)))*l)/(.5-l+(1.5+3*(1-2/(36-min(j))))*l*l)
    om=(e*(e-1/35))**.5
    g=34/35
    cap,up=[[k/1000 for k in v] for v in ceilings[i]]
    def rem(h):
        y=Y[h];v=z[h];P=p[h]
        return y*(y+v-1-2*e)-(P*e-v)*(v-2+(70-P)*e)/4-2*om*(max(0,y*(up[h]-y)))**.5
    lam=.34 if i in (22,23) else .31 if i in (12,17,22,23,24,26,27,28,29,30,31) else .25
    val=0
    for h in range(3):
        s,t=sorted(set(range(3))-{h})
        u,w,k,v,T,N,sig=map(float,factors(p[s],p[t]))
        r=u*rem(s)+(1-u)*rem(t)
        x=v*Y[s]+(1-v)*Y[t]
        H=(j[h]+2)*(34-j[h])/35
        d=Y[h]+1-z[h]
        if d>cap[h]:return None
        beta=(T-x)/(N-d)
        q=o[h]*H**.5
        M=(d*(H-q*q))**.5
        b=x/d-beta
        gap=(r/M-(sig+6*w*beta+2*g*w*b)*M-2*w*b*om*(q*d**.5 if i in (23,26,27,28,29,30,31) else (H*d)**.5))
        sub=(max(0,(2+1/35)*M-om*q*d**.5)**2/(N-d) if i in (23,26,27,28,29,30,31) else 0)
        if i in (27,28):lam=(.5,.5,.25)[h]
        if i in (26,29):lam=.34
        if i==30:lam=(.47,.47,.32)[h]
        if i==31:lam=.5
        val+=((10,10,19)[h] if i==30 else 1 if i==31 else (1,2,5)[h] if i==28 else (2,3,8)[h] if i in (27,29) else (1,2,6)[h] if i==26 else (4,7,21)[h] if i==22 else 1+(h==2)*(4 if i in (17,23) else 1))*(max(0,gap)**2/(2*g+(4/lam)*w*w*((g*q+om*H**.5)**2+comb(p[h]+4,2)*e*e-sub))+lam*(x*x/d+(T-x)**2/(N-d)-T*T/N))
    return val
def check(i):
    for cut,c,_ in floors[i]:
        l=cut/(1000 if i in (12,17,22,23,24,26,27,28,29,30,31) else 100)
        j=triples[i]
        e=(1/3+(1-2/(36-min(j)))*l)/(.5-l+(1.5+3*(1-2/(36-min(j))))*l*l)
        zy=[2*k*e for k in j]
        yy=[k/1000 for k in ceilings[i][1]]
        a=[]
        for _ in range(6000):
            y0=sorted([0.,1.,rng.random(),rng.random()])
            z0=sorted([0.,1.,rng.random(),rng.random()])
            y=[r-(sum(yy)-3*l)*(b-d) for r,b,d in zip(yy,y0[1:],y0)]
            z=[r-(sum(zy)-2)*(b-d) for r,b,d in zip(zy,z0[1:],z0)]
            v=test(i,l,y,z,[rng.random()**4 for k in j])
            if v is not None:a.append(v)
        assert len(a)>500 and min(a)>c/(1000 if i in (12,17,22,23,24,26,27,28,29,30,31) else 10)
        print('nonlinear checks',i,cut,len(a),min(a))
for degree in range(11,40,2):
 assert purity(degree)==odd(degree)
 print('odd purity',degree,purity(degree))
for i,t in enumerate(triples):
 sweep(i)
 check(i)
print('passed')
