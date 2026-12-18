"""Rational checks for balanced60.md. Run with assertions enabled."""
from fractions import Fraction as Q
from math import comb as C, isqrt
from verifybalanced48 import solve,verify

p,m,N = 20,30,60
n,t,n0 = C(60,2),190,C(40,2)
a = Q(1,3)
f,J = Q(C(20,10)**2,C(30,10)),t*t/(t+n*a)
tau = Q(C(18,2),C(36,2))
sig = Q(C(20,4),C(40,4))-6*tau*Q(t,n0)
j0,H0 = Q(29,30),Q(38,5)
lam = Q(12,25)

def G(x):
    return (x+a)/(9*x*x/2-x+Q(1,2))

# D, 1000 times threshold for the top (or individual) eigenvalue,
# 1000 times threshold for the sum, 10^5 times occupation cap.
cases = [(2,4750,8650,11734),(2,5850,8790,13139),(2,6552,8950,15071),
         (3,3530,10590,21850),(4,3400,13600,30402)]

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

# 1000 times left/right, W cap, 1000 times z, four column codes.
bands=[
    (4750,5450,70,0, "1234"),
    (5450,5850,50,0, "3435"),
    (5850,6050,49,1700, "3434"),
    (6050,6200,41,2175, "3636"),
    (6200,6320,37,2570, "3636"),
    (6320,6415,34,2920, "3636"),
    (6415,6490,32,3215, "7678"),
    (6490,6552,30,3455, "7878"),
]
cols = [
 "m11 m12 m15 m17 Z4 Z6 Z8 Z14 F",
 "m12 m17 m19 Z4 Z6 Z8 Z14 F r",
 "m9 m12 m13 m15 m17 m19 Z8 Z14 F",
 "m12 m15 m17 Z4 Z6 Z8 Z14 F r",
 "m9 m11 m12 m13 m15 m17 Z4 Z8 F",
 "m11 m12 m13 m15 m17 Z4 Z8 Z14 F",
 "m11 m12 m13 m15 m17 Z8 Z14 F z",
 "m12 m15 m17 Z6 Z8 Z14 F r z",
 "m11 m13 m15 m17 Z6 Z8 Z14 F z"
]

def root(x,up):
    k=10**6
    r=isqrt(k*k*x.numerator//x.denominator)
    assert Q(r,k)**2<=x<Q(r+1,k)**2
    return Q(r+int(up),k)

def plane(entry):
    l,u,_,z,_=entry
    l,u,z=Q(l,1000),Q(u,1000),Q(z,1000)
    e=G(l)
    assert Q(1,30)<=G(u)<=e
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
    D0=T*T-2*j0*z-y*(Z*Z+276*e*e)
    gap=4*A*D0-B*B
    assert T>3*Y>0 and U>0 and A>0 and gap>0
    return T,U,Y,A,gap

def basis(j):
    q=[Q(1),p*a]+[Q(i==j) for i in range(2,11)]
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

def systems():
    rows=[[] for _ in range(33)]
    for j in [0,*range(2,11)]:
        data,q,S=basis(j)
        def add(i,code,goal):
            rows[i].append([Q(1)]+[data[v] for v in cols[int(code)].split()]+[goal])
        h=Q(1,10)
        b=Q(17,5)
        alpha=(a/(a+h))**2
        tail=lambda x:q-2*h*t+n*h*h-(x-h)**2
        c0=lambda:(1-alpha)*t-alpha*h*h*n/a
        low=c0()+alpha*tail(h)/(b+a)
        for x in [Q(19,4),Q(39,10),Q(353,100)]:
            low-=alpha*(x-h)**2*(x-b)/((b+a)*(x+a))
        add(0,0,low-S)
        for i,(l,u,w,z,code) in enumerate(bands):
            l,u=Q(l,1000),Q(u,1000)
            L,h,delta=(Q(879,100),Q(1,10),Q(11,20)) if i<2 else (
                Q(179,20),Q(13,125),Q(2,5))
            assert L/2<l<u<L
            alpha=(a/(a+h))**2
            b=L-u
            d=lambda x:a/((h+a)*(x+a))
            beta=Q(3,2)+3*(h/(h+a)-h*d(b))
            A0=G(l)*(u-h)**4*d(u)**2
            A1=G(l)*(u-h)**2*(d(u)**2+d(b)**2)+d(b)**2*w*G(b)
            K=Q(38,56)**2*18/(4*delta)
            P=max(74/(4*d(u)),w*K*(1-G(b))/(b-Q(1,2)))
            loss=S-l*l/(l+a)-(t-l)**2/(n0-l-a)
            data['z']=data['Z4']/f+lam*loss-Q(z,1000)
            for side,y in enumerate([l,u]):
                R=S-c0()-alpha*(tail(y)/(L-y+a)+(y-h)**2/(y+a))
                data['r']=R
                idx=1+4*i+2*side
                add(idx,code[2*side],w-tail(l))
                add(idx+1,code[2*side+1],
                    (beta-delta)*data['m3']-P*R-K*(A0+A1*tail(l)))
    return rows

if __name__=="__main__":
    print("trial",f,"trace",C(40,20))
    assert Q(6552,1000)*(Q(6552,1000)-a)>Q(2,9)*m*(7-1+a*a)
    for case in cases:
        print("directions",case[0],*[v*1000//1 for v in recursion(case)])
    for entry in bands[2:]:
        print("square",entry[0],*[v*1000//1 for v in plane(entry)])
    bad=0
    for i,row in enumerate(systems()):
        w=solve(row)
        verify(row,w)
        print(i,w[0]*1000//1,min(w)*10**6//1)
        for j in range(10):
            x=w[:]
            x[j]+=Q(1,10**13)
            try:
                verify(row,x)
            except AssertionError:
                bad+=1
            else:
                raise AssertionError("accepted a changed coefficient")
    assert bad==330
    print(bad,"altered coefficients rejected")
