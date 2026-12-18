"""Supplementary arithmetic and rejection tests for the extended 12/14 split."""
from fractions import Fraction as R
from math import comb as C, prod
from pathlib import Path
import gzip
import json
from decimal import localcontext
from checktwelve28 import gaps, reject
import verifywalk26 as V
import replaywalk26 as A


def ratios(m,delta):
    j=(6,7,m-13)
    t=R(1716*C(m-7,6)*(100000+delta),C(m,6)*100000)
    count=0
    for u,a in ((0,1),(0,2),(1,0),(1,2)):
        for d in (1,2,3):
            x,y,z=sorted(q+d*((i==a)-(i==u)) for i,q in enumerate(j))
            if (x,y)==(6,7):
                assert (u,a,d)==(1,0,1)
            else:
                assert x+y<=12 or x<=3 or (x,y) in ((4,9),(5,8))
                alpha=R(C(j[u],d)*C(m-j[u]+d,d)*100000,
                        C(j[a]+d,d)*C(m-j[a],d)*(100000+delta))
                assert alpha*t==R(C(x+y,x)*C(x+z,x),C(m,x))
            count+=1 if d==1 else 3
    return count


def trial(m,edge):
    q=(6,7,m-13)
    # Paired split spectrum, primitive degree u=h-2t with t full pairs.
    def eig(r,k,t):
        u=k-2*t
        if r<u+t or m-r<t:return R(0)
        return R(C(m-u,r-u-t)*C(m-r+t,t)**2,C(m-u,t)*C(m,r))
    def dim(u):return C(2*m,u)-(C(2*m,u-2) if u>1 else 0)
    def mixed(i,j,k):
        for a in (i,j):
            assert sum(dim(k-2*t)*eig(q[a],k,t) for t in range(k//2+1))==C(2*q[a],k)
        return sum(dim(k-2*t)*eig(q[i],k,t)*eig(q[j],k,t) for t in range(k//2+1))
    def cub(i,t):
        return eig(q[i-1],2,t) if i<4 else R(q[i-4],m)
    def coord(key):
        if not key:return R(1)
        if len(key)==3:return mixed(*key)
        return sum(dim(2-2*t)*prod(cub(i,t) for i in key[1:]) for t in (0,1))
    caps=[R((r+1)*(m-r),m) for r in (*q,*(m-u for u in q))]
    rows,sizes=V.system(m,R(edge,10),caps,0)
    x={k:coord(k) for k in set().union(*rows)}
    res=[sum(x[k]*a for k,a in row.items()) for row in rows]
    off=5
    assert res[:off+2]==[0]*(off+1)+[1]
    for n in sizes:
        M=[[R(0)]*n for _ in range(n)]
        for i in range(n):
            for j in range(i+1):
                M[i][j]=M[j][i]=res[off]/(1+(i!=j))
                off+=1
        for i in range(n):
            p=M[i][i]
            assert p>=0
            if not p:assert not any(M[i][i:])
            else:
                for j in range(i+1,n):
                    for k in range(i+1,n):
                        M[j][k]-=M[j][i]*M[i][k]/p
    assert off==len(rows)
    return len(rows)

def wrong_move(m,edge,caps,delta):
    assert delta>0
    rows,sizes=V.system(m,R(edge,10),caps,delta)
    # First sandwich for an allowed move, receiver 0 and donor 1.
    start=sizes.index(8)+6
    pos=5+sum(n*(n+1)//2 for n in sizes[:start])
    assert sizes[start]==6
    tr=rows[pos][()]
    bad=R(100000,100000+delta)
    assert tr==C(2*m-12,2)-C(14,2)
    off=0
    sandwich=0
    for n,block in A.alternate(m,A.R(edge,10),[A.R(d) for d in caps],delta):
        if n==6:sandwich+=1
        if sandwich==6:break
        off+=len(block)
    assert off==pos and block[0][()]==tr
    # On common paired inputs the two operators have the same eigenvalue
    # on the pair line. F_{j'}/F is exactly one for this permutation.
    assert bad*R(7*(m-6),m)<R(7*(m-6),m)
    def compare(v):assert v==C(2*m-12,2)-C(14,2)
    compare(tr)
    return reject(compare,tr+(bad-1)*C(2*m-12,2))

def stress(record):
    m,e,delta,v,w,d,piv,Y=record
    bad=[record[:-1]+[Y[:-1]],record[:-2]+[piv[::-1],Y],record[:-3]+[d+1,piv,Y]]
    for i in (0,3,5,6,7,83,88,105,112,113,125,126,146,147,178,201,240,398,600,732,733,734,742,-1):
        z=Y[:]
        z[i]+=1
        bad.append(record[:-1]+[z])
    bad.extend([[m,e-1]+record[2:],[m,e+1]+record[2:],[m,e,delta+1]+record[3:]])
    return sum(reject(fn,b) for fn in [V.check,A.replay] for b in bad)


def contraction():
    # Orthogonal projector on the diagonal Johnson slice. A row is constant
    # by distance i. Contraction makes consecutive values have ratio
    # -(i+1)/(N-h-i); the diagonal is fixed by rank divided by dimension.
    tests=bad=0
    for m in (501,796,1500):
        N=2*m
        js=(6,7,m-13)
        caps=[R((r+1)*(m-r),m) for r in (*js,*(m-r for r in js))]
        rows=V.system(m,R(44,10),caps,0)[0][-15:]
        for ix,(a,b) in enumerate(((12,12),(12,14),(14,14))):
            for h in range(8,13):
                row=rows[3*(h-8)+ix]
                diag=1-R(h,N-h+1)
                for i in range(h):
                    assert (i+1)*R((-1)**i,C(N-h,i))+(N-h-i)*R((-1)**(i+1),C(N-h,i+1))==0
                for overlap in (range(a+1) if ix==1 else [a]):
                    # Equal inputs in a self trace; free overlaps in the mixed trace.
                    def tr(t):return C(overlap,t)
                    actual=sum(q*(tr(key[-1]) if key else 1) for key,q in row.items())
                    expected=0
                    for t in range(h+1):
                        n=sum(C(overlap,u)*C(a-overlap,h-u)*C(u,t)*C(b-u,h-t)
                              for u in range(t,h+1))
                        expected+=n*diag*(-1)**(h-t)/C(N-h,h-t)
                    assert actual==(1+(ix==1))*expected
                    if ix==1 and expected:bad+=reject(lambda x:equal(x,actual),expected)
                    tests+=1
    print(tests,'Johnson comparisons;',bad,'omitted cross factors rejected')


def equal(x,y):
    assert x==y


def main():
    contraction()
    total=corrupt=tests=paired=0
    least=1
    points=[]
    samples={501,795,796,1000,1500}
    with gzip.open(Path(__file__).with_name('walk26.jsonl.gz'),'rt') as f:
        for line in f:
            z=json.loads(line)
            m,e,delta,v,w=z[:5]
            points.append(m)
            total+=ratios(m,delta)
            if m in samples or m in (min(V.AUX),max(V.AUX)):
                paired+=trial(m,e)
            if m in samples or m in (min(V.AUX),max(V.AUX)):
                corrupt+=stress(z)
            if delta:
                j=(6,7,m-13)
                caps=[R((q+1)*(m-q),m) for q in (*j,*(m-t for t in j))]
                corrupt+=wrong_move(m,e,caps,delta)
                continue
            for i in range(10):
                u=v[:]
                y=w[:]
                if i<4:u[i]=1
                else:y[i-4]=[100001,100000]
                corrupt+=reject(V.parameters,7,m-13,u,y)
                corrupt+=reject(A.validate,m,u,y)
            with localcontext() as ctx:
                ctx.prec=90
                for gap in gaps(7,m-13,v,w):
                    assert gap>0
                    tests+=1
                    least=min(least,gap)
    for fn in (V.coverage,A.cover):
        fn(points)
        for i in [0,294,295,999,1000,len(points)-1]:
            corrupt+=reject(fn,points[:i]+points[i+1:])
            corrupt+=reject(fn,points[:i]+[points[i-1]]+points[i+1:])
    print(total,'comparisons;',tests,'decimal checks; minimum',least)
    print(corrupt,'rejections;',paired,'paired entries')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    main()
