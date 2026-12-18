"""Independent finite-sector checks and states with two occupied pairing modes."""
from math import comb
from fractions import Fraction as Q


def sectors(M):
    count=sharp=0
    for b in range(2,33):
        r=b//2
        k=M-b%2
        # r whole pairs in the extremal sector (zero or one fixed single).
        target=Q(comb(k,r-1)*(k-r+1)**2,k*comb(k,r))
        assert target==Q(r*(k-r+1),k)
        if r>=2:
            assert target>Q(r*(k-r),k-1)
            sharp+=1
        for singles in range(b%2,b+1,2):
            p=(b-singles)//2
            K=M-singles
            rate=Q(comb(K,p-1)*(K-p+1)**2,K*comb(K,p)) if p else Q(0)
            assert rate<=target
            if singles>b%2:assert rate<target
            count+=1
    return count,sharp


def branches(m,k,n,p):
    # Orthogonal sum of two normalized paired states on disjoint supports,
    # with squared amplitudes p and 1-p. No one- or two-body cross terms.
    y=Q(27,10)
    d=16-Q(240,m)-Q(330,m*m)
    H=d*(d-y)
    def branch(j,a):
        u=Q(16,j)*a
        lam=(j-15)*u
        other=a*Q(240,j*(j-1))
        assert lam+(comb(2*j,2)-1)*other==496*a
        assert other<y
        return lam,u,lam*(lam-y)/H
    L,a,w=branch(k,p)
    V,b,z=branch(n,1-p)
    assert k+n<=m and d>=L>=V>y and L>5
    assert max(0,L-5)+max(0,V-5)<=d-5
    purity=2*(k*a*a+n*b*b)
    delta=purity-Q(512,m)
    assert delta>=0
    T=L*w+V*z
    e=2*b*z
    E=2*a*w+e
    D=L*w
    assert T>D and e>0
    mu=Q(16,m)
    xi=2*(16-L)/15
    assert 2*a<=xi and (2*a-2*mu)**2<=delta*(xi/L-Q(2,m))
    cp=min((31*(5-y)+d-L)/H,(T-D)/y**2)
    assert z/n<=cp*b
    assert 2*z<2*(T-D)/y
    assert max(0,e-2*mu*(T-D)/y)**2<=delta*cp*e
    for i in (1,8,16):
        th=Q(i,32)
        rhs=2*a*w+(2*mu*(T-D)/y+delta*cp/(4*th))/(1-th)
        assert E<=rhs
    assert T<=d+265*delta/H
    # At a false upper mass D the residual trace cap is zero.
    assert 2*z>2*(D-D)/y


if __name__=='__main__':
    if not __debug__:raise RuntimeError("enable assertions")
    count=sharp=total=0
    for m in (800,801,840,859,900,1000,1100,1200,1400,1599,1600):
        a,b=sectors(m)
        count+=a
        sharp+=b
        for k,n in ((100,75),(300,100),(m//2,m//3),(m-100,100)):
            for p in (Q(3,5),Q(2,3),Q(3,4)):
                branches(m,k,n,p)
                total+=1
    print("sectors, smaller bounds refuted, two active branches, Young tests",count,sharp,total,3*total)
