"""Supplementary checks of the uniform argument. Standard library and local helpers."""
from math import comb as C, factorial
from fractions import Fraction as Q
from random import Random
from integer import wedge,norm,sgn,scale,conj
from split import matrix,mm,star
from checkfourall import paired


def projections(v,p):
    return [sum(Q((-1)**i*C(h+i,h)**2,C(2*p+2*h+i+1,i))*v[h+i]
                for i in range(len(v)-h)) for h in range(len(v))]


def direct(r,k,l,trial):
    m=r+k+l
    a=2*r
    rng=Random(100*m+10*r+k)
    def sample(h):
        if trial:return paired(m,h)
        return {sum(1<<i for i in rng.sample(range(2*m),2*h)):
                (rng.randint(-3,4),rng.randint(-5,2)) for _ in range(31)}
    X,Y=sample(r),sample(l)
    full=(1<<(2*m))-1
    V={full^j:scale(conj(z),sgn(j,full^j)) for j,z in Y.items()}
    def trace(U):
        return [Q(norm(mm(star(matrix(X,i)),matrix(U,i))),norm(X)*norm(U))
                for i in range(a+1)]
    T,U=trace(Y),trace(V)
    for h in range(a+1):
        assert U[h]==sum((-1)**i*C(a-i,h-i)*T[i] for i in range(h+1))
    f=Q(C(r+k,r)*C(r+l,r),C(m,r))
    assert U[-1]==Q(norm(wedge(X,Y)),norm(X)*norm(Y))
    assert (U[-1]==f)==trial
    for z,p in ((T,k),(U,l-r)):
        v=projections(z,p)
        assert min(v)>=0
        assert (sum(v[1::2])==0)==trial
        for i in range(a+1):
            assert z[i]==sum(Q(C(j,i)**2,C(2*p+2*j,j-i))*v[j] for j in range(i,a+1))


def errtable(r,k,l):
    a=2*r
    z=Q(1,2*k)+Q(1,2*(l-r));alpha=Q(1,2*k)/z
    e=max((a+1-h)*h*h for h in range(1,a+1))*z
    w=[Q(1)]
    for h in range(1,a+1):w.append(w[-1]*(a-h+1 if h%2 else 1/(h*h*z)))
    def D(h,j):return (-1)**j*C(a-j,h-j)*w[j]/w[h] if j<=h else Q()
    def R(s,h,j):
        return (-1)**(j-h)*C(j,h)**2*w[j]/(w[h]*C(2*s+h+j+1,j-h)) if j>=h else Q()
    for i in range(a+1):
        factor=lambda h:2**abs(h//2-i//2)
        c=sum(abs(D(h,i))*factor(h) for h in range(i,a+1))
        assert c<=2+2*e and c-1-(i%2==0 and i<a)<=Q(31,10)*e
        for s,t in [(k,alpha),(l-r,1-alpha)]:
            v=sum(abs(R(s,h,i)-(h==i)+t*(i==h+1))*factor(h) for h in range(1,a,2))
            assert v<=3*e*t*t
    return e

def exact_dual(r,k,l):
    a=2*r
    tau=Q(1,2*k)+Q(1,2*(l-r))
    s=[Q(1)]
    for i in range(1,a+1):
        s.append(s[-1]*(a+1-i if i%2 else 1/(i*i*tau)))
    def column(j):
        T=[s[h]*(h==j) for h in range(a+1)]
        U=[sum((-1)**i*C(a-i,h-i)*T[i] for i in range(h+1)) for h in range(a+1)]
        q=projections(T,k)
        w=projections(U,l-r)
        return ([v[i]/s[i] for v in (q,w) for i in range(1,a,2)]+[U[a]/s[a]])
    B=[column(i) for i in range(1,a+1)]
    for i in range(a):
        p=next(h for h in range(i,a) if B[h][i])
        B[p],B[i]=B[i],B[p]
        B[i]=[x/B[i][i] for x in B[i]]
        for j in range(a):
            if j!=i:B[j]=[x-B[j][i]*y for x,y in zip(B[j],B[i])]
    u=[-row[-1] for row in B]+[Q(1)]
    x,y=u[:r],u[r:]
    for i in range(r):
        assert 0<3*y[i]<4*x[i]<5*y[i]
        assert 3*y[i]<5*y[i+1] and 3*y[i+1]<5*y[i]
    val=sum(p*q for p,q in zip(column(0),u,strict=True))
    assert val*s[a]==Q(C(k+r,r)*C(l+r,r),C(k+l+r,r))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    for case in ((1,2,2),(2,2,3),(2,1,2),(3,1,3),(3,2,3)):
        for flag in (True,False):
            direct(*case,flag)
    print('10 complementary and projected-trace controls')
    for r in [1,2,3,4,6,9,16,21,32]:
        d=max((2*r+1-h)*h*h for h in range(1,2*r+1))
        assert errtable(r,64*d,64*d+r)==Q(1,64)
        assert errtable(r,64*d,64*d*23+r)<Q(1,64)
        assert errtable(r,64*d*23,64*d+r)<Q(1,64)
    print('27 weighted-norm controls')

    for r in range(1,10):
        d=max((2*r+1-h)*h*h for h in range(1,2*r+1))
        for x,y in [(64,64),(33,1056),(1056,33)]:
            assert Q(1,2*x)+Q(1,2*y)<=Q(1,64)
            exact_dual(r,x*d,y*d+r)
    print('27 exact dual solves with paired constant and strict ratios')
