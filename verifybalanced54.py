"""Exact rational verification of balanced54.md, with assertions enabled."""
from fractions import Fraction as Q
from math import comb as C
from verifybalanced48 import solve, verify

k,p,m,N = 9,18,27,54
n,t = C(N,2),C(p,2)
a,h = Q(1,3),Q(1,10)
H,L = Q(589,100),Q(204,25)
l,r = L-3,Q(11,2)
f,J = Q(C(p,k)**2,C(m,k)),Q(t*t,t+n*a)
alpha = (a/(a+h))**2

def G(u):
    return (u+a)/(9*u**2/2-u+Q(1,2))

def c(d,s):
    ell = m-(d+1)//2+s+1
    v = 1-Q(2*(s+1),s*ell)
    assert 0<v<1
    return v

def recursion(D):
    e,u = {2:(Q(163,1000),L),3:(Q(237,1000),Q(99,10)),4:(Q(352,1000),Q(12))}[D]
    assert e>(G(H)+G(L-H) if D==2 else D*G(u/D))
    def back(d):
        v = {d//2+1:Q(0)}
        for s in range(d//2,0,-1):
            v[s] = 1+c(d,s)*v[s+1]+(d-2*s)*e/s
        return v
    b,B = back(p-1),back(p)
    prod,loss = Q(1),2*D*a
    out = []
    for s in range(1,6):
        assert u>0
        out.append(u)
        prod *= u
        loss *= b[s]
        u = (u-1-loss/(s*prod))/c(p,s)
    assert u>B[6]
    return [*out,u,B[6]]

def rate(y):
    return a/((h+a)*(y+a))
d0,d1 = rate(H),rate(L-H)
beta = Q(3,2)+3*(h/(h+a)-h*d1)
g = G(r)
A0 = g*((H-h)**2*d0)**2
A1 = g*(H-h)**2*(d0*d0+d1*d1)+22*d1*d1*G(L-H)
delta = Q(3,5)
b0 = Q(34,50)
K = b0*b0*18/(4*delta)
P = 66/(4*d0)

def constants():
    assert (N,p)==(54,18)
    assert H*(H-a)>Q(2,9)*m*(Q(19,3)-1+a*a)
    assert 2<L-H<3<l<r<H
    assert G(Q(1,2))<=1 and G(L-H)+(L-H-Q(1,2))>1
    assert C(p,3)*36<66*C(2*p,3)
    assert 0<22*K<P
    assert Q(337,5)-2*h*t+n*h*h-(r-h)**2<22
    assert beta>delta and f==Q(C(18,9)**2,C(27,9))
    print("trial",f,"trace",C(36,18))
    def D3(v):
        return (v-h)**2*(v-3)/(v+a)
    j = Q(33,10)
    assert L/2<L-j<l
    assert D3(l)>max(2*D3(L/2)+D3(j),D3(L-j)+2*D3(j))
    for D in (2,3,4):
        print("recursion",D, *[v*1000//1 for v in recursion(D)])

def systems():
    R = [[] for i in range(4)]
    for j in [0,*range(2,10)]:
        q = [Q(1),p*a]+[Q(i==j) for i in range(2,10)]
        q += q[-2::-1]
        S = [sum((-1)**i*C(p-i,s)*q[i] for i in range(p-s+1))
             for s in range(p+1)]
        theta = []
        for i in range(p):
            theta.append(q[i]-sum(Q(C(p-v,i-v)**2,C(N-2*v,i-v))*theta[v]
                                  for v in range(i)))
        w,Z = {},{}
        for i in range(0,p+1,2):
            Z[i] = S[i]-sum(C(p-v,p-i)*C(2*p-v-i,p-i)*z for v,z in w.items())
            w[i] = Z[i]/C(2*p-2*i,p-i)
        assert sum(w.values())==1 and theta[1]==0
        F = S[0]
        def tail(y):
            return q[2]-2*h*t+n*h*h-(y-h)**2
        def rem(y):
            T = (1-alpha)*t-alpha*h*h*n/a+alpha*(tail(y)/(L-y+a)+(y-h)**2/(y+a))
            return (S[2]-J*(F-f))/f-T
        row = [Q(1),F-f,*[theta[i] for i in [9,11,13,15]],Z[4],Z[6],Z[12]]
        for M,trg in zip(R,[-rem(l),-rem(r),
                Q(27,500)*(Q(337,5)-q[2])-rem(H),
                (beta-delta)*theta[3]-P*rem(H)-K*(A0+A1*tail(r))]):
            M.append(row+[trg])
    return R

if __name__=="__main__":
    constants()
    rejected = 0
    for i,M in enumerate(systems()):
        v = solve(M)
        verify(M,v)
        print("identity",i+1,*[x*10**7//1 for x in v])
        for j in range(k):
            bad = v[:]
            bad[j] += Q(1,10**11)
            try:
                verify(M,bad)
            except AssertionError:
                rejected += 1
            else:
                raise AssertionError("accepted changed weight")
    assert rejected==36
    print(rejected,"altered weights rejected")
