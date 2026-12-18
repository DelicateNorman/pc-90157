"""Boundary and finite-factor tests independent of the polynomial fit."""
from fractions import Fraction as Q
from math import comb
from checkmodes32 import paired


def finite(m,b):
    # Uniform powers on K pairs, one additional fixed single on odd degrees.
    # The unnormalized removal sums K modes coherently in one two-form.
    K=m-b%2
    r=b//2
    scale=1
    T=[]
    for i in range(r+1):
        T.append(comb(K,r-i)*scale**2)
        scale*=K-r+i+1
    T.append(0)
    bad=0
    for i in range(1,r+1):
        p=m-15+i
        act=2*(r-i)*T[i]
        scalar=K*T[i]
        def rhs(k):
            return T[i-1]*(scalar+(1-Q(2*(i+1),i*k))*T[i+1]+Q(act,i))
        assert T[i]**2==rhs(p)
        if i<r:
            assert T[i]**2>rhs(p-1)
            bad+=1
    return r,bad


def subset(m,k):
    # Paired state supported on only k canonical pairs.
    lam=Q(16*(k-15),k)
    other=Q(240,k*(k-1))
    assert lam+(comb(2*k,2)-1)*other==496
    d=Q(16*m*(m-15)-330,m*m)
    assert (lam<=d)==(k<=m-2)
    y=Q(27,10)
    if lam<=y or lam>d:return 0
    assert other<y
    w=lam*(lam-y)/d/(d-y)
    a=Q(16,k)
    mu=Q(16,m)
    delta=32*(a-mu)
    E0=2*a*w
    T=w*lam
    q=E0/T
    assert 0<w<=1 and q>0
    A=2*mu/y
    B=A*lam*(lam-y)**2/d/(d-y)
    assert 2*w*mu/T==A-B/T
    c=w/16
    assert 2*k*(w/k)**2==c*E0
    assert (q-A+B/T)**2*T<=delta*c*q
    if k==m-2:assert q*q*T>delta*c*q
    assert T<=d+300*delta/d/(d-y)
    return 1


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    cases=(1600,1601,1720,1880,2100,2262,2400,2800,3200,3599,3600)
    good=bad=n=0
    for m in cases:
        paired(m)
        for b in (31,32):
            u,v=finite(m,b)
            good+=u
            bad+=v
        n+=sum(subset(m,k) for k in (17,18,19,20,22,31,32,63,64,100,250,500,m//2,m-12,m-3,m-2,m-1,m))
    print('sharp step tests, stronger factors refuted, active subsets, normalizations',good,bad,n,15*len(cases))
