"""Determinant controls for mixed removal maps and odd-degree purities. Uses NumPy."""
from checkmaps56 import matrix,star,remove,mult,reduced,step,sample,basis
from checkprimitive80 import prodw,power,mass
from math import comb as C
from fractions import Fraction as Q
from itertools import permutations
import numpy as np

def maps(p,s,t,paired):
    n=p+s+t
    if paired: X,Y,Z=[power(n//2,h//2)for h in [p,s,t]]
    else: X,Y,Z=[sample(n,h)for h in [p,s,t]]
    def rem(r,A,B):
        return (-1)**r*matrix(n,r,p+r,lambda u:star(n,prodw(remove(u,A),B)))
    A,B=rem(2,Y,Z),rem(2,Z,Y)
    A3,B3=rem(3,Y,Z),rem(3,Z,Y)
    M=step(n,p+2,2,A+B)
    W=mult(n,3,p,star(n,prodw(Y,Z)))
    assert np.array_equal(M,2*(A3+B3)+W)
    assert not np.array_equal(M,2*(A3+B3)-W)
    # The cross term is obtained in a separate basis, on exchanged indices.
    tr=[]
    for k in range(0,min(s,t)+1):
        R=reduced(n,k,s,Y);S=reduced(n,k,t,Z)
        tr.append(np.vdot(R,S))
    assert np.vdot(A,B)==sum((-1)**i*C(i,2)*v for i,v in enumerate(tr))
    for i,Q0 in ((s,A),(t,B)):
        assert np.vdot(Q0,Q0)==sum((-1)**k*C(i-k,2)*v for k,v in enumerate(tr))
    if paired:
        top=prodw(X,prodw(Y,Z))[(1<<n)-1]
        for r,T,U in [(2,A,B),(3,A3,B3)]:
            L=mult(n,r,p,X).conj().T
            for d,J,F in [(s,T,Y),(t,U,Z)]:
                assert np.array_equal(mass(F)*(L@J),top*reduced(n,r,d,F))

def odd(n,p):
    X=sample(n,p)
    traces=[]
    for k in range(p+1):
        B=reduced(n,k,p,X)
        traces.append(int(np.vdot(B,B).real))
    assert traces==traces[::-1]
    z=[]
    for j in range(p+1):
        u=sum((-1)**i*C(p-i,j)*v for i,v in enumerate(traces))
        t=u-sum(v*C(p-h,j-h)*C(2*p-j-h,p-h)for h,v in enumerate(z))
        z.append(Q(t,C(2*(p-j),p-j)))
    assert sum(z)==mass(X)**2 and min(z)>=0 and not any(z[::2])
    for r,v in enumerate(traces):
        assert sum(u*sum((-1)**l*C(p-j,l)**2*C(j,r-l) for l in range(r+1)) for j,u in enumerate(z))==v
    return sum(v>0 for v in z)

def main():
    cases=0
    for p,s,t in permutations((2,4,6)):
        for flag in [False,True]:
            maps(p,s,t,flag);cases+=1
    print('mixed map tests',cases)
    print('odd weights',[(p,odd(10,p)) for p in (3,5,7)])
    for r in range(5,9):
        j=r,17-r,12
        val=Q(C(17,r)*C(12+r,r),C(29,r))
        for x,y,z in permutations(j):
            assert Q(C(x+y,x)*C(x+z,x),C(29,x))==val
        moves=[]
        for q in range(1,4):
            row=[]
            for a,b in permutations(range(3),2):
                v=sorted(t+q*((i==b)-(i==a))for i,t in enumerate(j))
                if v[0]+v[1]>17 or (v[0]+v[1]==17 and v[0]>r):continue
                gain=Q(1)
                for k in range(q):
                    u,w=j[a]-k,j[b]+k
                    gain*=Q(u*(30-u),(w+1)*(29-w))
                assert gain*val==Q(C(v[0]+v[1],v[0])*C(29-v[1],v[0]),C(29,v[0]))
                assert (gain==1)==(tuple(v)==j)
                row.append(10*a+b)
            moves.append(row)
        print('half-degrees',j,val,moves)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    main()
