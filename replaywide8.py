"""Reconstruct the eight-particle identities from transfer coordinates. Standard library."""
from fractions import Fraction as R
from math import comb as C
from pathlib import Path
import json


def value(p,x,y):
    return sum(c*x**i*y**j for i,j,c in p)


def at(data,k,l):
    m=4+k+l
    y=[R(value(n,k,l),value(d,k,l)) for n,d in data]
    f=R(C(4+k,k)*C(m-4,k),C(m,k))
    # A single weight W_s is set to one and all other weights to zero.
    for s in range(9):
        T=[sum((-1)**i*C(8-s,i)*C(2*l-s,i)*C(s,h-i) for i in range(h+1))
           for h in range(9)]
        # T_h are transfer sums on X and the complement of Y.
        q=[R(0)]*9
        for j in range(8,-1,-1):
            q[j]=R(T[j])-sum(C(h,j)**2*q[h]/C(2*k+2*h,h-j) for h in range(j+1,9))
            assert isinstance(q[j],(int,R))
        F=C(2*l+8,8) if s==0 else 0
        facts=[v for j in (1,3,5,7) for v in (int(s==j),q[j])]
        assert f-F==sum(a*b for a,b in zip(facts,y,strict=True))


def sign(p,a,b):
    # Forward differences on a triangular grid, first in the second variable.
    d=max(i+j for i,j,c in p)
    rows=[]
    for i in range(d+1):
        vals=[value(p,a+i,b+j) for j in range(d-i+1)]
        z=[]
        while vals:
            z.append(vals[0])
            vals=[v-u for u,v in zip(vals,vals[1:])]
        rows.append(z)
    assert rows[0][0]>0
    tested=0
    for j in range(d+1):
        col=[rows[i][j] for i in range(d-j+1)]
        while col:
            assert col[0]>=0
            col=[v-u for u,v in zip(col,col[1:])]
            tested+=1
    return tested


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    data=json.loads(Path(__file__).with_name('wide8.json').read_text())
    assert len(data)==8 and all(len(p)==2 for p in data)
    degrees=[(max(i+j for i,j,c in n),max(i+j for i,j,c in d)) for n,d in data]
    assert sum(b for a,b in degrees)==134 and max(a-b for a,b in degrees)==8
    cuts=(9481,364,195,138,108,91,79,71,64,59,56,52,50,47,45,44,42,41,40,39,38,37,37)
    count=sum(sign(p,a,b) for a,b in enumerate(cuts,15) for pair in data for p in pair)
    print('Newton coefficients',count,flush=True)
    nodes=0
    for i in range(171):
        for j in range(171-i):
            at(data,37+i,37+j)
            nodes+=1
    print(nodes,'nodes',9*nodes,'weight equations',flush=True)
    bad=0
    for pair in data:
        for p in pair:
            p[0][-1]+=1
            try:at(data,38,43)
            except AssertionError:bad+=1
            else:raise AssertionError('changed coefficient undetected')
            p[0][-1]-=1
    assert bad==16
    print('altered numerator/denominator controls',bad)
