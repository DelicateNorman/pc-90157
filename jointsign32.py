"""Cubic exclusion and effective loss at m=45."""
from fractions import Fraction as Q
from math import comb as C
from shortsign32 import coeff
from shortpower32 import sine,KERNEL,expand,certificate
from jointprofile32 import K,gap

def signs():
    sine(KERNEL)
    assert Q(16*29,45)<Q(13,4)**2
    poly=expand(KERNEL,45)
    n,low=certificate(poly)
    assert n==135751 and low>306000000
    a,b,c,d=[Q(C(16,i),C(45,i)) for i in range(1,5)]
    s=a-7*b+12*c-6*d
    assert s<0 and 3*(b-2*c+d)+s/45<Q(43,25)**2*(a-b)**2
    B=[]
    for i in range(1,9):
        p=Q(C(8,i),C(37,i))
        h=Q(C(29,i),C(16,i))
        assert p<K and 1-Q(16,37)>=(p if i==1 else p*(1+2*h))
        B.append(2*p*h/(K+(p if i==1 else -p)))
    H=Q(11,75)
    J=Q(31,25)
    D=B[1]
    assert B[0]>D and D-max(B[2:])>(B[0]-D)*(J-H)/(1+H)
    X=Q(29,45)
    def v(y):return (y+Q(1,5000))**2/Q(153,500)
    def f(y):
        r=(v(y)+y*y/10+H*(1-y*y))/(1+H)
        M=D*(1-y*y)+(B[0]-D)*r
        return (K-y+(1-K)*X*X)*M-2*X*X*(1-y)**2
    top=max(coeff(f,K,Q(1),3))
    assert top<0,top
    turn=K-25*v(K)/86
    assert 0<turn<K
    for x in (0,turn,K):
        assert K*K-x*x+Q(5,6)*(1-Q(11,10)*x*x-v(K)-min(v(K),Q(86,25)*(K-x)))>gap
    print('marked',len(poly),n,low,top)
