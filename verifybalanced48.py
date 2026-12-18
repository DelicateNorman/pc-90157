"""Exact endpoint and recursion checks for balanced48.md; run with assertions."""
from fractions import Fraction as Q
from math import comb as C

a, h, e = Q(1,3), Q(1,10), Q(7,40)
limits = {7:(Q(91,20), Q(7)), 8:(Q(261,50), Q(15,2))}

def g(x):
    return (x+a)/(Q(9,2)*x*x-x+Q(1,2))

def c(d,r,m):
    return 1-Q(2*(r+1),r*(m-(d+1)//2+r+1))

def bounds(d,m):
    B = {d//2+1:Q(0)}
    for r in range(d//2,0,-1):
        assert 0<c(d,r,m)<1
        B[r] = 1+c(d,r,m)*B[r+1]+(d-2*r)*e/r
    return B

def recursion(k):
    p,m = 2*k,3*k
    H,L = limits[k]
    U = Q(2*k+1,3)
    beta = Q(k-1,2*(2*k-1))
    assert beta/(1-beta)<a and a==(1-3*a*a)/2
    margin = H*(H-a)-Q(2,9)*m*(U-1+a*a)
    assert margin>0 and 2<L-H<L/2<H<U
    assert g(H)+g(L-H)<e
    B,V = bounds(p-1,m),bounds(p,m)
    y = (L-1-4*a*B[1]/L)/c(p,1,m)
    assert y>0
    z = (y-1-2*a*B[1]*B[2]/(L*y))/c(p,2,m)
    assert z>V[3]
    return (margin,e-g(H)-g(L-H)),(B[1],B[2],V[3],y,z)

def indices(k,side):
    return (list(range(9,16,2)),[4,10]) if (k,side)==(8,0) else (
        list(range(7,2*k,2)),[4])

def system(k,side):
    H,L = limits[k]
    x = H if side else L/2
    b = L-x
    p,N = 2*k,6*k
    t,n = C(p,2),C(N,2)
    f,J = Q(C(p,k)**2,C(3*k,k)),Q(t*t,t+n*a)
    ii,jj = indices(k,side)
    system = []
    for v in [0,*range(2,k+1)]:
        q = [Q(1),p*a]+[Q(i==v) for i in range(2,k+1)]
        q += q[-2::-1]
        theta = []
        for i in range(p):
            theta.append(q[i]-sum(Q(C(p-j,i-j)**2,C(N-2*j,i-j))*theta[j]
                                  for j in range(i)))
        assert theta[1]==0
        D = [sum((-1)**i*C(p-i,r)*q[i] for i in range(p-r+1))
             for r in range(p+1)]
        F,S = D[0],D[2]
        weights = {}
        for r in range(0,p+1,2):
            weights[r] = (D[r]-sum(C(p-j,p-r)*C(2*p-j-r,p-r)*w
                                    for j,w in weights.items()))/C(2*p-2*r,p-r)
        assert sum(weights.values())==1
        Z = [C(2*p-2*j,p-j)*weights[j] for j in jj]
        alpha = a*a/(h+a)**2
        T = ((1-alpha)*t-alpha*h*h*n/a
             +alpha*(q[2]-2*h*t+h*h*n-(x-h)**2)/(b+a)
             +alpha*(x-h)**2/(x+a))
        system.append([Q(1),F-f,*[theta[i] for i in ii],*Z,f*T+J*(F-f)-S])
    return system

def solve(rows):
    n = len(rows)
    A = [row[:] for row in rows]
    for i in range(n):
        j = next(j for j in range(i,n) if A[j][i])
        A[i],A[j] = A[j],A[i]
        A[i] = [x/A[i][i] for x in A[i]]
        for j in range(n):
            if j!=i:
                A[j] = [u-A[j][i]*v for u,v in zip(A[j],A[i])]
    return [row[-1] for row in A]

def verify(rows,weights):
    assert len(weights)==len(rows) and min(weights)>0
    for row in rows:
        assert sum(x*y for x,y in zip(row,weights))==row[-1]

def floors(v):
    return [1000*x//1 for x in v]

if __name__=="__main__":
    rejected = 0
    for k in limits:
        m,v = recursion(k)
        print(k,"cap margins",*m,"recursion",*floors(v))
        print("trial",Q(C(2*k,k)**2,C(3*k,k)),"trace",C(4*k,2*k))
        for side in (0,1):
            R = system(k,side)
            w = solve(R)
            verify(R,w)
            print(k,side,"coefficients",*floors(w))
            for i in range(k):
                bad = w[:]
                bad[i] += Q(1,10**12)
                try:
                    verify(R,bad)
                except AssertionError:
                    rejected += 1
                else:
                    raise AssertionError("accepted a changed coefficient")
    assert rejected==30
    print("30 altered coefficients rejected")
