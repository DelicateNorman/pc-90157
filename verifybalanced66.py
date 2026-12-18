"""Rational checks for balanced66.md. Run with assertions enabled."""
from fractions import Fraction as Q
from math import comb as C, isqrt
from verifybalanced48 import solve,verify

p,m,N = 22,33,66
n,t,n0 = C(N,2),231,C(2*p,2)
a = Q(1,3)
f,J = Q(C(p,11)**2,C(m,11)),t*t/(t+n*a)
tau = Q(C(20,2),C(40,2))
sig = Q(C(22,4),C(44,4))-6*tau*Q(t,n0)
j0,H0 = Q(32,33),Q(91,11)
lam = Q(21,50)

def G(x):
    return (x+a)/(9*x*x/2-x+Q(1,2))

# D, 1000 times threshold for the top (or individual) eigenvalue,
# 1000 times threshold for the sum, 10^5 times occupation cap.
cases = [(2,5100,9420,10637),(2,5450,9450,10820),(2,5950,9500,11321),
         (2,6350,9550,11952),(2,6650,9620,12496),(2,6850,9680,12892),
         (2,7219,9750,14005),(3,3850,11550,19811)]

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

# Codes are zero based. Bands: l,u,L,h,z (thousandths);
# successive W limits and hundredths of delta; codes by endpoint.
cols = [
 'm19 m21 Z4 Z6 Z8 Z10 Z16 Z20 F R',
 'm5 m11 m14 m15 m17 m19 m21 Z4 Z16 F',
 'm11 m14 m17 m19 m21 Z4 Z8 Z10 F lo',
 'm11 m14 m15 m17 m19 m21 Z4 Z8 Z16 F',
 'm5 m14 m15 m17 m19 m21 Z4 Z10 Z16 F',
 'm14 m19 m21 Z4 Z6 Z8 Z10 Z20 F R',
 'm5 m13 m15 m17 m19 Z4 Z10 Z16 Z20 F',
 'm5 m14 m15 m17 m19 m21 Z4 Z16 F z',
 'm11 m14 m15 m17 m19 Z4 Z8 Z16 F lo',
 'm14 m17 m19 Z4 Z6 Z8 Z10 Z16 F R',
 'm5 m13 m15 m17 m19 Z10 Z16 Z20 F z',
 'm5 m11 m13 m15 m17 m19 Z10 Z16 F z',
 'm5 m11 m14 m15 m17 m19 Z16 F lo z',
 'm11 m14 m15 m17 m19 m21 Z4 Z8 F lo',
 'm5 m11 m15 m17 m19 Z10 Z16 F lo z',
 'm11 m14 m15 m17 m19 m21 Z16 F lo z',
 'm5 m9 m13 m15 m17 m19 Z10 F z R',
 'm5 m13 m15 m17 m19 m21 Z10 Z16 F z',
 'm11 m14 m15 m17 m19 Z10 Z16 F lo z',
 'm9 m13 m15 m17 m19 Z10 F lo z R',
 'm5 m13 m15 m17 m19 m21 Z10 F lo z',
 'm11 m14 m17 m19 Z4 Z8 Z10 Z16 F R',
]
bands = [
    (0, 5100, 9420, 100, 0, [[102, 66], [116, 65], [140, 65]], [0, 1, 2, 2]),
    (5100, 5450, 9450, 101, 0, [[77, 58], [90, 63], [115, 68]], [0, 3, 2, 2, 0, 1, 2, 2]),
    (5450, 5950, 9500, 101, 0, [[80, 62], [110, 70]], [0, 3, 2, 0, 4, 2]),
    (5950, 6350, 9550, 104, 0, [[68, 54], [102, 70]], [0, 1, 2, 5, 6, 2]),
    (6350, 6650, 9620, 104, 1892, [[50, 46], [95, 70]], [0, 7, 8, 9, 10, 8]),
    (6650, 6850, 9680, 104, 2693, [[30, 46], [54, 56], [82, 68]], [9, 11, 12, 13, 9, 10, 12, 13]),
    (6850, 7000, 9750, 104, 3301, [[21, 46], [38, 45], [54, 52], [75, 60]], [9, 11, 14, 15, 2, 9, 16, 14, 15, 2]),
    (7000, 7090, 9750, 104, 3847, [[12, 38], [30, 38], [65, 62]], [9, 16, 17, 18, 9, 19, 20, 18]),
    (7090, 7150, 9750, 104, 4188, [[10, 38], [30, 38], [62, 54]], [9, 19, 20, 12, 21, 19, 20, 12]),
    (7150, 7190, 9750, 104, 4426, [[9, 38], [28, 38], [60, 54]], [21, 19, 20, 12, 21, 19, 20, 12]),
    (7190, 7205, 9750, 104, 4585, [[8, 38], [25, 38], [58, 54]], [21, 19, 20, 12, 21, 19, 20, 12]),
    (7205, 7219, 9750, 104, 4640, [[8, 38], [25, 38], [58, 54]], [21, 19, 20, 12, 21, 19, 20, 12]),
]

def root(x,up):
    k=10**6
    r=isqrt(k*k*x.numerator//x.denominator)
    assert Q(r,k)**2<=x<Q(r+1,k)**2
    return Q(r+int(up),k)

def plane(entry):
    l,u,_,_,z,_,_=entry
    l,u,z=Q(l,1000),Q(u,1000),Q(z,1000)
    e=G(l)
    assert Q(1,m)<=G(u)<=e
    w=root(e*(e-Q(1,m)),True)
    c=lambda x:(t-x)/(n0-x-a)
    v=u/(u+a)-c(u)
    D=sig+6*tau*c(l)+2*tau*j0*v
    assert min(D,v)>0 and sig+6*tau*c(u)>0
    r=l*(l-a-2*e)-(p*e-2*a)**2/2
    M=root((u+a)*H0,True)
    T=r/M-D*M
    U=(r/M+D*root((u+a)*H0,False))/(2*H0)
    Y=2*tau*v*root(u+a,True)*w
    Z=w*root(H0,True)
    # Square the positive lower bound. Drop the fourth power,
    # bound -2 U Y q^3 from below on [0,3], drop +Y^2 q^2.
    y=z*4*tau*tau/lam
    A=2*T*U-6*U*Y-y*j0*j0
    B=2*T*Y+2*y*j0*Z
    D0=T*T-2*j0*z-y*(Z*Z+325*e*e)
    gap=4*A*D0-B*B
    assert T>3*Y>0 and U>0 and A>0 and gap>0
    return T,U,Y,A,gap

def basis(j):
    q=[Q(1),p*a]+[Q(i==j) for i in range(2,12)]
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
        gap=16429116-253614*b[1]-3044*b[3]-283*b[19]-78351*b[21]-17326*b[20]
        assert gap>=0
        gaps.append(gap)
    assert Q(16429116-253614*Q(23,3),17326)==Q(7242371,8663)<837
    for j in range(4):
        z=(3-j)*(42-j)
        y=C(3-j,2)*C(43-j,2)
        assert z<=40+Q(2,41)*y
    assert Q(6*837,41)<123
    return [i for i,g in enumerate(gaps) if not g]

def systems():
    rows=[[] for _ in range(sum(len(v[-1]) for v in bands))]
    for j in [0,*range(2,12)]:
        data,q,S=basis(j)
        idx=0
        for i,(l,u,L,h,z,parts,codes) in enumerate(bands):
            l,u,L,h,z=[Q(x,1000) for x in (l,u,L,h,z)]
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
                b=Q(385,100)
                W=W0
                d0=d1=d(b)
                A0=r=Q(0)
                debt=sum((v-h)**2*(v-b) for v in (u,L-u))
                assert b<L-u<=u
                def R(y):
                    return base-alpha*W/(b+a)+d0**2*debt
            assert b>2 and 0<d0<=d1
            beta=Q(3,2)+3*(h/(a+h)-h*d1)
            if z:
                loss=S-l*l/(l+a)-(t-l)**2/(n0-l-a)
                data['z']=data['Z4']/f+lam*loss-z
            it=iter(codes)
            for y in ([l,u] if i else [u]):
                data['R']=R(y)
                low=0
                for step,(w,delta) in enumerate([parts[-1]]+parts):
                    if step==0:
                        target=w-W
                    else:
                        data['lo']=W-low
                        K=Q(42,62)**2*18/(4*Q(delta,100))
                        P=max(10/d0,w*K*(1-G(b))/(b-Q(1,2)))
                        A1=r+d1*d1*w*G(b)
                        target=(beta-Q(delta,100)-Q(123,4)/P)*data['m3']-P*R(y)-K*(A0+A1*W)
                        assert low<w
                        low=w
                    names=cols[next(it)].split()
                    rows[idx].append([Q(1)]+[data[key] for key in names]+[target])
                    idx+=1
            assert next(it,None) is None
        assert idx==len(rows)
    return rows

if __name__=="__main__":
    print("trial",f,"trace",C(44,22))
    assert Q(7219,1000)*(Q(7219,1000)-a)>Q(2,9)*m*(Q(23,3)-1+a*a)
    print("mixed equality indices",mixed())
    for case in cases:
        print("directions",case[0],*[v*1000//1 for v in recursion(case)])
    for entry in bands[4:]:
        print("square",entry[0],*[v*1000//1 for v in plane(entry)])
    bad=0
    tests=systems()
    minimum=1
    constants=[]
    for i,row in enumerate(tests):
        w=solve(row)
        verify(row,w)
        minimum=min(minimum,min(w))
        constants.append(w[0])
        for j in range(11):
            x=w[:]
            x[j]+=Q(1,10**13)
            try:
                verify(row,x)
            except AssertionError:
                bad+=1
            else:
                raise AssertionError("accepted a changed coefficient")
    assert bad==len(tests)*11
    print(len(tests),"systems; minimum coefficient x 10^9",minimum*10**9//1)
    k=0
    for i,entry in enumerate(bands):
        j=k+len(entry[-1])
        print(i,"constant floors x 1000",*[v*1000//1 for v in constants[k:j]])
        k=j
    print(bad,"altered coefficients rejected")
