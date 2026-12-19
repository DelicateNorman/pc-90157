"""Exact nested-prefix prices by matrices of divided powers."""
from fractions import Fraction as Q
from math import comb as C
from verifytwelve28 import pd
from functools import cache

K=Q(89,400)
N=C(45,16)
def matrix(row,u,v,l):
    c,i,*weights,top=row
    p,q,a,b,s,t=[Q(z,10000) for z in weights]
    R=(32-l-u-v)//2
    y=Q(i,20)
    B=5-c
    Z=Q(top,10**6)-(p+q+a+b)*K**2-Q(32,45)*(5*s+c*t)
    size=min(R,B-v)+1
    mass=[C(40-u,R-j)*C(B-v,j) for j in range(size)]
    scale=45*160000*10000*N
    vec=[]
    for j in range(size):
        w=l+v+2*j
        cost=Z+s*w+t*l-(R-j)*(41-u-R+j)-y*y*j*(B-v-j+1)
        if u==0:
            cost+=Q(C(40,R-j),N)*(a*(w in (0,2,10))+b*(w in (0,8,10)))
        for k in range(j+1):
            val=cost*mass[j] if j==k else -y*mass[k]*(R-k)*(B-v-k) if j==k+1 else Q(0)
            if u==v==0:
                val+=Q(mass[j]*mass[k],N)*(p*(l in (0,2,2*c))+q*(l in (0,2*c-2,2*c)))
            assert (val*scale).denominator==1
            vec.append(int(val*scale))
    pd([0]*5+vec,[size])
    return size

def price(row):
    c,i,p,q,a,b,s,t,top=row
    assert c in (3,4) and 0<i<20 and min(p,q,a,b)>=0
    assert all(type(x) is int for x in row)
    blocks=pivots=0
    for l in range(2*c+1):
        for v in range(6-c):
            for u in range((l+v)%2,33-l-v,2):
                pivots+=matrix(row,u,v,l)
                blocks+=1
    return blocks,pivots
