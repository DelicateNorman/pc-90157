"""Determinant and sampling checks for phases.md. Exact Gaussian integers."""
from fractions import Fraction as Q
from itertools import combinations
from random import Random
from integer import mult, conj, scale, wedge, inner
from split import lin, matrix, mm, star

def moments():
    rng=Random(193)
    sets=list(combinations(range(12),4))
    assert len(sets)==495
    for x in ([1]*6+[-1]*6,[1]*11+[-11],[1,0,-1]+[0]*9,
              [rng.randint(-30,30) for _ in range(12)]):
        t=[12*y-sum(x) for y in x]
        a=sum(y*y for y in t)
        b=Q(sum(y**4 for y in t),a*a)
        samples=[sum(t[i] for i in I) for I in sets]
        mean=[Q(sum(z**k for z in samples),495) for k in range(5)]
        assert mean[1]==0 and mean[2]==a*Q(8,33)
        assert mean[3]==Q(16,165)*sum(y**3 for y in t)
        assert mean[3]**2*50*a**3==mean[2]**3*33*sum(y**3 for y in t)**2
        assert mean[4]/mean[2]**2==33*(7-4*b)/80
        assert max(y*y for y in samples)<=11*mean[2]
        print("normalized moments (third squared, fourth)",mean[3]**2/mean[2]**3,mean[4]/mean[2]**2)

def J(X):
    R={}
    for i,v in X.items():
        a,b=(k for k in range(24) if i>>k&1)
        c,d=a^1,b^1
        R[(1<<c)+(1<<d)]=scale(conj(v),(-1)**(a+b+int(c>d)))
    return R

def pairing():
    rng=Random(975)
    def form():
        return {sum(1<<i for i in I):(rng.randrange(-4,5),rng.randrange(-4,5))
                for I in combinations(range(24),2)}
    p,q=form(),form()
    w={3<<(2*i):(1,0) for i in range(12)}
    top={(2**24-1)^(a+b):(1,0) for a,b in combinations(w,2)}
    left=wedge(wedge(p,q),top)[2**24-1]
    A,B=mult(inner(w,p),inner(w,q)),inner(J(p),q)
    assert left==(A[0]-B[0],A[1]-B[1]) and any(B)
    assert J(J(p))==p
    R=lin((1,p),(1,J(p)))
    H=matrix(R,1)
    Jo=lin((-1,matrix(w,1)))
    assert J(R)==R and inner(w,R)[1]==0
    assert mm(H,Jo)==star(mm(H,Jo))
    assert mm(mm(H,Jo),Jo)==mm(Jo,{i:conj(x) for i,x in mm(H,Jo).items()})
    assert mm(matrix(p,1),Jo)!=star(mm(matrix(p,1),Jo))
    print("conjugate pairing and Hermitian direction passed; unprojected direction rejected")

if __name__=="__main__":
    moments()
    pairing()
