"""Nested matrices on divided powers; exact treatment at both fillings."""
from fractions import Fraction as Q
from math import comb as C
from functools import cache
from verifytwelve28 import pd

# K, effective loss, number of pairs after the first prefix, short offset
params={28:(401,0,3,41),29:(382,0,3,42),38:(267,441,4,29),39:(259,463,4,36)}

def matrix(row,u,v,l):
    m,b,c,i,*weights,top=row
    N=C(m,16)
    K=Q(params[m][0],1000)
    n=m-b
    p,q,a,f,s,t=[Q(z,10000) for z in weights]
    R=(32-l-u-v)//2
    y=Q(i,20)
    B=b-c
    Z=Q(top,10**6)-(p+q+a+f)*K**2-Q(32,m)*(b*s+c*t)
    lo=max(0,R+u-n)
    hi=min(R,B-v)
    if hi<lo:return 0
    mass={j:C(n-u,R-j)*C(B-v,j) for j in range(lo,hi+1)}
    scale=m*10**10*N
    vec=[]
    for j in range(lo,hi+1):
        w=l+v+2*j
        cost=Z+s*w+t*l-(R-j)*(n+1-u-R+j)-y*y*j*(B-v-j+1)
        if u==0:
            cost+=Q(C(n,R-j),N)*(a*(w in (0,2,2*b))+f*(w in (0,2*b-2,2*b)))
        for k in range(lo,j+1):
            val=cost*mass[j] if j==k else -y*mass[k]*(R-k)*(B-v-k) if j==k+1 else Q(0)
            if u==v==0:
                val+=Q(mass[j]*mass[k],N)*(p*(l in (0,2,2*c))+q*(l in (0,2*c-2,2*c)))
            assert (val*scale).denominator==1
            vec.append(int(val*scale))
    size=hi-lo+1
    pd([0]*5+vec,[size])
    return size


def price(row):
    m,b,c,i,p,q,a,f,s,t,top=row
    assert b==params[m][2] and 1<=c<b and 0<i<20 and min(p,q,a,f)>=0
    assert all(type(x) is int for x in row)
    sizes=[matrix(row,u,v,l) for l in range(2*c+1) for v in range(b-c+1)
           for u in range((l+v)%2,min(m-b,32-l-v)+1,2)]
    return sum(map(bool,sizes)),sum(sizes)
