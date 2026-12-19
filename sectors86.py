"""Active pairing bounds by scalar norming and weighted sector estimates, m=43."""
from functools import cache
from pathlib import Path
from math import comb as C,isqrt
import json,gzip
try:
    from gmpy2 import mpq as Q
except ImportError:
    from fractions import Fraction as Q
GRID=10**8
MULT=10**11
RAD=10**18
def upper(u):
    return Q(isqrt(int(u*RAD**2))+1,RAD)
def lower(u):
    return upper(u)-Q(1,RAD)
def wedge(m,r,k):
    return Q(C(r+k,r)*C(m-k,r),C(m,r))
def outside(b,u,v):
    i,j,k=sorted([u,v,2*b-u-v])
    assert i>=0 and k<=2*b
    if i<=1:return Q(1)
    if i==2 and j%2:return wedge(b-1,1,(j-1)//2)
    if all(not w%2 for w in (i,j,k)):return wedge(b,i//2,j//2)
    return wedge(b+1,(i+1)//2,(j+1)//2)
def levels(b):
    return [(s,2*j+s%2) for s in (0,1,2) for j in range(b+1-s%2)]
@cache
def coeff(b):
    m=43;n=m-b
    L=levels(b);q=len(L)
    P=2*(b+1)
    # T maps two short inputs to the last projection; U maps short and last to short.
    U=[[] for _ in range(P)]
    f=wedge(m,8,8)
    for part in (0,1):
        for h,(u,j) in enumerate(L):
            for t,(v,k0) in enumerate(L):
                if v!=u:continue
                k=k0 if part else 2*b-k0
                i=2*b-j-k
                if i<0:continue
                assert i%2==0
                a=(27 if part else 8)-i//2
                s=8-(j+u)//2
                r=(8 if part else 27)-(k+u)//2
                assert min(a,s,r)>=0 and a+s+r==n-u
                z=wedge(n-u,a,s)*Q(C(n-u,a),C(n,a))
                price=upper(z*outside(b,i,j)/f)
                idx=2*b-i if part else i
                U[part*(b+1)+idx//2].append((h,t+(0 if part else q),price))
    wa=[lower(Q(C(n,8-i),C(m,8))) for i in range(2)]
    wz=[lower(Q(C(n,16-i),C(m,16))) for i in range(2)]
    return U,wa,wz
def check_PD(M):
    N=len(M)
    d=list(range(N))
    for i in d:
        a=M[i][i]
        assert a>0,i
        nxt=[j for j in range(i+1,N) if M[i][j]]
        for u,x in enumerate(nxt):
            k=M[i][x]/a
            for y in nxt[u:]:M[x][y]-=k*M[i][y]
    return N
def leaf(b,price,tilt,l,H,row):
    assert all(type(v) is int for v in row)
    s=2*b+2
    assert len(row)==7+3*s and row[0] in (0,1)
    assert min(row[4:])>=0
    mode=row[0]
    E,F,V,o, *rest=[Q(v,MULT) for v in row[1:]]
    B=rest[:s]
    x,k=rest[s:s+2]
    up=rest[s+2:2*s+2]
    lo=rest[2*s+2:]
    L=levels(b);q=len(L)
    n=43-b
    U,aw,zw=coeff(b)
    bound=mode*(385-Q(price,100))+E+F+x*Q(119,250)+k*Q(451,2000)
    M=[[Q(0)]*(2*q) for _ in range(2*q)]
    for i,(a,j) in enumerate(L):
        r=16-(j+a)//2
        gain=r*(n-a-r+1)+Q(tilt,100)*(Q(j,2)-Q(16*b,43))
        M[i][i]=E-V*j-2*o*(a==1)
        M[i+q][i+q]=F+Q(j,2)*V+o*(a==1)+mode*(385-gain)
    for i,h in enumerate([*range(b+1),*range(q,q+b+1)]):
        u=Q(l[i],GRID)
        v=Q(H[i],GRID)
        c=B[i]
        if i<2:c+=aw[i]*x
        if b+1<=i<=b+2:c+=zw[i-b-1]*k
        bound+=up[i]*v*v-lo[i]*u*u-c*u*v/(u+v)
        M[h][h]+=up[i]-lo[i]+c/(u+v)
        for a,d,t in U[i]:
            M[min(a,d)][max(a,d)]-=t*B[i]/(2 if a!=d else 1)
    assert bound<0,float(bound)
    return check_PD(M)
def check(record):
    b,p,t,tree=record
    assert b in (3,4,5) and all(type(v) is int for v in (b,p,t))
    nodes=iter(tree)
    def walk(l,h):
        row=next(nodes)
        if len(row)>2:return 1,1-row[0],leaf(b,p,t,l,h,row)
        i,u=row
        assert type(i) is int and type(u) is int and 0<=i<2*(b+1) and l[i]<u<h[i]
        a=h.copy();a[i]=u
        d=l.copy();d[i]=u
        return tuple(j+k for j,k in zip(walk(l,a),walk(d,h)))
    result=walk([0]*(2*b+2),[GRID]*(2*b+2))
    assert next(nodes,False) is False and result[0]*2==len(tree)+1
    return result
LIST=[[3,37568,550],[4,36070,375],[4,36080,460],[4,36085,352],[5,34755,400]]

def records():
    with gzip.open(Path(__file__).with_name('sectors86.jsonl.gz')) as f:
        data=list(map(json.loads,f))
    assert [w[:3] for w in data]==LIST
    return data

def sectors():
    for r in records():print('active',*r[:3],*check(r))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    sectors()
