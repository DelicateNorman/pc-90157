"""Rational checks for balanced72.md. Run with assertions enabled."""
from fractions import Fraction as Q
from math import comb as C, isqrt
from verifybalanced48 import solve,verify

p,m,N = 24,36,72
n,t,n0 = C(N,2),276,C(2*p,2)
a = Q(1,3)
f,J = Q(C(p,12)**2,C(m,12)),t*t/(t+n*a)
from pathlib import Path
import json
cols,bands=json.loads(Path(__file__).with_name("balanced72.json").read_text())

def G(x):
    return (138*x+50)/(639*x*x-150*x+75)

# D, 1000 times threshold for the top (or individual) eigenvalue,
# 1000 times threshold for the sum, 10^5 times occupation cap.
cases = [(2,5150,10110,9561),(2,5550,10130,9643),(2,6000,10160,9898),
         (2,6450,10210,10317),(2,6910,10280,10942),(2,7120,10330,11269),
         (2,7290,10380,11546),(2,7515,10430,12028),(2,7714,10470,12548),
         (3,4100,12300,18109)]

def recursion(entry):
    D,H,L,e = entry
    H,L,e = Q(H,1000),Q(L,1000),Q(e,100000)
    if D==2:
        assert L/2<=H and L-H>=2 and e>=G(H)+G(L-H)
    else:
        assert H*D==L and e>=D*G(H)
    def c(d,s):
        t=1-Q(2*(s+1),s*(m-(d+1)//2+s+1))
        assert 0<t<1
        return t
    def back(d):
        B={d//2+1:Q(0)}
        for s in range(d//2,0,-1):
            B[s]=1+c(d,s)*B[s+1]+(d-2*s)*e/s
        return B
    lo,hi=back(p-1),back(p)
    u,v,w=L,2*D*a,Q(1)
    out=[]
    for s in range(1,7):
        assert u>0
        out.append(u)
        v*=lo[s]
        w*=u
        u=(u-1-v/(s*w))/c(p,s)
    assert u>hi[7]
    return out+[u,hi[7]]

def basis(j):
    q=[Q(1),p*a]+[Q(i==j) for i in range(2,13)]
    q+=q[-2::-1]
    S=[sum((-1)**i*C(p-i,s)*q[i] for i in range(p-s+1))
       for s in range(p+1)]
    theta=[]
    for i in range(p+1):
        theta.append(q[i]-sum(Q(C(p-v,i-v)**2,C(N-2*v,i-v))*theta[v]
                              for v in range(i)))
    w,Z={},{}
    for i in range(0,p+1,2):
        Z[i]=S[i]-sum(C(p-v,p-i)*C(2*p-v-i,p-i)*z for v,z in w.items())
        w[i]=Z[i]/C(2*p-2*i,p-i)
    assert sum(w.values())==1 and theta[1]==0
    data={'m'+str(i):x for i,x in enumerate(theta)}
    data.update({'Z'+str(i):x for i,x in Z.items()})
    data['F']=S[0]-f
    return data,q[2],(S[2]-J*data['F'])/f

def mixed():
    gaps=[]
    for j in range(p+1):
        b=[]
        for r in range(p+1):
            z=C(p-j,r)*C(p+1-j+r,r)
            b.append((-1)**r*(z-sum((-1)**i*C(p-i,r-i)*b[i] for i in range(r))))
        gap=(17691587380600-235915024345*b[1]+318374688768*b[24])*66
        gap-=166898754960*b[3]+17274460*b[7]+3092021620*b[20]
        gap-=30485447001*b[21]+3782498975915*b[23]
        gap-=1035680856474*b[22]
        assert gap>=0
        gaps.append(gap)
    assert Q(17691587380600-235915024345*Q(25,3)+318374688768,15692134189)==Q(48132010599479,47076402567)<1023
    for j in range(4):
        assert (3-j)*(46-j)<=44+Q(2,45)*C(3-j,2)*C(47-j,2)
    assert Q(6*1023,45)<137
    return [i for i,g in enumerate(gaps) if not g]

def systems():
    rows=[[] for _ in range(sum(len(t[4])*(len(t[5])+2) for t in bands))]
    for j in [0,*range(2,13)]:
        data,q,S=basis(j)
        idx=0
        for i,(l,u,L,h,initial,parts,mx,rcode) in enumerate(bands):
            l,u,L,h=[Q(x,1000) for x in (l,u,L,h)]
            assert not i or L/2<l<u<L
            alpha=(a/(a+h))**2
            W0=q-2*h*t+n*h*h
            base=S-(1-alpha)*t+alpha*h*h*n/a
            d=lambda v:a/((a+h)*(a+v))
            if i:
                W=W0-(l-h)**2
                b=L-u
                d0,d1=d(u),d(b)
                A0=G(l)*(u-h)**4*d0**2
                r=G(l)*(u-h)**2*(d0**2+d1**2)
                def R(y):
                    return base-alpha*((W0-(y-h)**2)/(L-y+a)+(y-h)**2/(y+a))
            else:
                b=Q(42,10)
                W=W0
                d0=d1=d(b)
                A0=r=Q(0)
                debt=sum((v-h)**2*(v-b) for v in (u,L-u))
                assert b<L-u<=u
                def R(y):
                    return base-alpha*W/(b+a)+d0**2*debt
            assert b>2 and 0<d0<=d1
            beta=Q(3,2)+3*(h/(a+h)-h*d1)
            loss=S-l*l/(l+a)-(t-l)**2/(n0-l-a)
            for side,y in enumerate([l,u] if i else [u]):
                data['R']=R(y)
                names=cols[rcode[side]].split()
                assert all(v.startswith(('m','Z')) or v=='F' for v in names)
                rows[idx].append([Q(1)]+[data[key] for key in names]+[Q(mx,1000)-R(y)])
                idx+=1
                low=0
                for step,(w,delta,prop,z,*codes) in enumerate([parts[-1]]+parts):
                    legal={'R','F'}
                    if step==0:
                        target=w-W
                        code=initial[side]
                    else:
                        code=codes[side]
                        data['lo']=W-low
                        legal.add('lo')
                        if prop:
                            data['z']=(data['Z4']+data['Z6']/4)/f+Q(prop,100)*loss-Q(z,1000)
                            legal.add('z')
                        K=Q(46,68)**2*18/(4*Q(delta,100))
                        yt=w/(2*b*b)+Q(mx,1000)*((1+3*h)*((L-l if i else b)+a)/(b-a))**2
                        P=max(11/d0,K*min(yt,w*(1-G(b))/(b-Q(1,2))))
                        A1=r+d1*d1*w*G(b)
                        target=(beta-Q(delta,100)-Q(137,4)/P)*data['m3']-P*R(y)-K*(A0+A1*W)
                        assert low<w and delta>0
                        low=w
                    names=cols[code].split()
                    assert all(v.startswith(('m','Z')) or v in legal for v in names)
                    rows[idx].append([Q(1)]+[data[key] for key in names]+[target])
                    idx+=1
        assert idx==len(rows)
    return rows

if __name__=="__main__":
    print("trial",f,"trace",C(48,24))
    print("mixed equality indices",mixed())
    for case in cases:
        print("directions",case[0],*[v*1000//1 for v in recursion(case)])
    bad=0
    tests=systems()
    minimum=1
    constants=[]
    for i,row in enumerate(tests):
        w=solve(row)
        verify(row,w)
        minimum=min(minimum,min(w))
        constants.append(w[0])
        for j in range(12):
            x=w[:]
            x[j]+=Q(1,10**13)
            try:
                verify(row,x)
            except AssertionError:
                bad+=1
            else:
                raise AssertionError("accepted a changed coefficient")
    assert bad==len(tests)*12
    print(len(tests),"systems; minimum coefficient x 10^9",minimum*10**9//1)
    print("minimum constant x 1000",min(constants)*1000//1)
    print(bad,"altered coefficients rejected")
