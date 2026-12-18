"""Exact complex exterior products and Gram controls."""
from fractions import Fraction as Q
from itertools import combinations,permutations
from math import comb as C
from random import Random
from integer import inner,norm,adjoint,wedge,mult,conj,scale
from split import matrix,mm,star,subsets


def paired(m,j):
    p=[(1,0),(0,1),(-1,0),(0,-1)]
    A={}
    for I in combinations(range(m),j):
        z=(1,0)
        for i in I:z=mult(z,p[i%4])
        A[sum(3<<(2*i) for i in I)]=z
    return A


def control(m,k,kind):
    rng=Random(10*m+k)
    n=2*m
    if kind=='paired':
        X,Y=paired(m,2),paired(m,k)
    elif kind=='stationary':
        X,Y={15:(0,1)},{((1<<(2*k))-1)<<4:(-1,0)}
    else:
        def sample(a):
            return {sum(1<<i for i in rng.sample(range(n),a)):
                    (rng.randrange(-9,10),rng.randrange(-9,10)) for _ in range(27)}
        X,Y=sample(4),sample(2*k)
    Z=wedge(X,Y)
    F=norm(Z)
    assert F>0
    f=Q(C(k+2,2)*C(m-k,2),C(m,2))
    assert Q(F,norm(X)*norm(Y))<=f
    if kind=='sparse':
        assert X!=Y
        assert any(z[1] for z in X.values())
    T=[norm(mm(star(matrix(X,i)),matrix(Y,i))) for i in range(5)]
    vec=[{v:(1,0)} for v in subsets(n,2)]
    A=[adjoint(g,X) for g in vec]
    B=[adjoint(g,Y) for g in vec]
    L=[wedge(a,Y) for a in A]
    R=[wedge(X,b) for b in B]
    def S(r,b):return sum((-1)**i*C(b-i,r)*v for i,v in enumerate(T) if i<=b)
    h=sum(map(norm,L))
    t=sum(map(norm,R))
    assert F==S(0,2*k) and h==S(2,4) and t==S(2,2*k)
    r,s=map(sum,zip(*(inner(l,u) for l,u in zip(L,R))))
    assert s==0 and r==T[2]-3*T[3]+6*T[4]
    if kind=='sparse':
        assert T[3]>0 and r!=T[2]+3*T[3]+6*T[4]
        print(m,k,kind,'mixed trace',r)
        return
    W=[adjoint(g,Z) for g in vec]
    assert sum(map(norm,W))==C(2*k+4,2)*F
    for l,a,U in ((L,A,X),(R,B,Y)):
        for i,w in enumerate(W):
            for j,v in enumerate(l):
                assert scale(inner(w,v),norm(U))==scale(inner(a[i],a[j]),F)
    def gram(U):
        V=matrix(U,2)
        return mm(V,star(V))
    V=gram(Z)
    if kind=='paired':
        assert Q(F,norm(X)*norm(Y))==f
        assert Z=={i:scale(z,C(k+2,2)) for i,z in paired(m,k+2).items()}
        p=paired(m,1)
        for j,U in [(2,X),(k,Y),(k+2,Z)]:
            g=gram(U)
            lo=Q(j*(j-1),m*(m-1))
            top=Q(j*(m+1-j),m)
            for I in combinations(range(n),2):
                for J in combinations(range(n),2):
                    def line(t):
                        return p.get(sum(1<<i for i in t),(0,0))
                    a,b=mult(line(I),conj(line(J)))
                    u=norm(U)*(top-lo)/m
                    want=(a*u+lo*(I==J)*norm(U),b*u)
                    assert g.get((I,J),(0,0))==want
    else:
        assert F==1<f
    # Check the final compression with the true F in the top Gram,
    # including a nonmaximal stationary case where F>=f would be false.
    z=[Q(C(j,2),C(k+2,2)) for j in (2,k)]
    mass=[6,C(2*k,2)]
    d=C(2*k+4,2)
    top=Q((k+2)*(m-k-1),m)
    V0=[gram(X),gram(Y)]
    g0=[[h,r],[r,t]]
    res=[]
    for i,U in enumerate([X,Y]):
        for j,H in enumerate([X,Y]):
            D=Q(g0[i][j],F)-mass[i]*z[j]-mass[j]*z[i]+d*z[i]*z[j]
            cross=(Q(inner(V0[i],V0[j])[0],norm(U)*norm(H))
                  -z[i]*Q(inner(V,V0[j])[0],F*norm(H))
                  -z[j]*Q(inner(V,V0[i])[0],F*norm(U))
                  +z[i]*z[j]*Q(norm(V),F*F))
            res.append(D-cross/top)
    a,b,c,d=res
    assert a>=0 and b==c and d>=0 and a*d>=b*b
    assert (not any(res))==(kind=='paired')
    print(m,k,kind,'Gram differences',a,b,d)


def boundaries():
    for m in (4,5,6,7,8,10,17,64):
        for k in range(1,m-2):
            l=m-2-k
            f=Q(C(k+2,2)*C(m-k,2),C(m,2))
            for a,b,c in permutations((2,k,l)):
                assert Q(C(a+b,a)*C(a+c,a),C(m,a))==f
            if min(k,l)==1:assert f==Q(3*(m-2),m)
    print('two-particle boundary and permutations verified')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    boundaries()
    for m,k in ((4,1),(6,2),(7,2),(8,3),(9,3),(10,4)):
        control(m,k,'paired')
    for m,k in ((6,2),(8,3),(10,4),(14,5)):
        control(m,k,'sparse')
    control(10,4,'stationary')
