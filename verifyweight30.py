"""Exact largest-ratio and threshold certificates in thirty orbitals."""
from fractions import Fraction as Q
from math import comb as C
from itertools import combinations_with_replacement as tuples
from functools import cache
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError("run with assertions enabled")

table = """2-3-10 811 818 744 611 2601 3201 3667 1867 2601 3786
2-4-9 787 822 687 589 2601 3610 3898 1867 3201 3914
2-5-8 773 826 645 586 2601 3806 3973 1867 3667 3978
2-6-7 766 828 614 594 2601 3928 3983 1867 3913 3978
3-3-9 750 725 725 546 3201 3201 3874 2601 2601 3891
3-4-8 706 720 649 520 3201 3585 3938 2601 3201 3944
3-5-7 677 718 588 521 3201 3772 3944 2601 3667 3939
3-6-6 667 718 544 544 3201 3890 3890 2601 3873 3873
4-4-7 637 630 630 495 3573 3573 3932 3201 3201 3926
4-5-6 588 620 554 506 3567 3754 3871 3201 3667 3853"""
limits = {s:list(map(int,l)) for s,*l in map(str.split,table.splitlines())}
weights = {(3,5,7):Q(1003,1000), (4,5,6):Q(53,50)}
keys = sorted('W'+s for s in limits)+['C3-5-7']


def trial(a,b,c):
    assert a+b+c==30 and all(t>=0 and t%2==0 for t in (a,b,c))
    return Q(C((a+b)//2,a//2)*C((a+c)//2,a//2), C(15,a//2))


def target(stage,a,b,c):
    if stage=='C':return Q(1)
    return weights.get(tuple(sorted((a//2,b//2,c//2))),Q(1))


def setup(key):
    assert key in keys
    d=tuple(2*int(i) for i in key[1:].split('-'))
    v=sorted(set(d))
    blocks=list(tuples(v,2))
    coords=[(a,b,j) for a,b in blocks for j in range(max(0,a+b-30),a+1)
            if a!=b or j%2==0]
    cubes=list(tuples(range(1,2*len(v)),3))
    return d,v,blocks,coords,cubes


def overlap(key):
    ks=[a//2 for a in setup(key)[0]]
    raw=limits[key[1:]]
    sigma=Q(raw[0],1000)
    x,y,z=[Q(i,15-i) for i in ks]
    assert Q(1,2)<sigma<1 and sigma**2-sigma+2*x*y*z>=0
    x,y,z=[Q(C(i,2),C(15-i,2)) for i in ks]
    assert sigma*sigma>x*y and sigma**3>sigma*(x*y+x*z+y*z)+2*x*y*z
    t=3*sigma/(2-sigma)
    for pos,b in enumerate(ks):
        h=Q(raw[pos+1],1000)
        i,j=ks[pos-2],ks[pos-1]
        u,v=4*h-(t-h)**2,4-(t-h)**2
        assert 0<h<t and u>0 and v>0 and u*u>v*v*Q(i*j,(15-i)*(15-j))
        for k,ix in [(b,4),(15-b,7)]:
            d0=Q((k+1)*(15-k),15)
            d=Q(raw[pos+ix],1000)
            assert d>1 and (d>=d0 or 4*(k+1)*d*(d-1)>=15*k*(d0-1+h*h))


def active(v,i):
    return [a for a in v if i<=min(a,30-a)]


def positive(n,raw):
    A = [[0]*n for _ in range(n)]
    for (i,j),x in zip(tuples(range(n),2),raw,strict=True):
        assert type(x)==int
        A[i][j]=A[j][i]=x
    H=[list(map(Q,row)) for row in A]
    for k in range(n):
        assert H[k][k]>0
        for i in range(k+1,n):
            for j in range(k+1,n):
                H[i][j]-=H[i][k]*H[k][j]/H[k][k]
    return A


def parse(key,cert):
    d,v,*_=setup(key)
    size=2*len(v)
    rows={}
    for name,*args,w in cert:
        ix=(name,*args)
        assert ix not in rows and all(type(a)==int for a in args)
        if name in ('one','f','tr','F'):
            assert type(w)==int and (name in ('one','f') or w>=0)
            rows[ix]=w
        elif name=='M':
            i,=args
            assert 1<=i<=11 and active(v,i)
            rows[ix]=positive(len(active(v,i)),w)
        else:
            rows[ix]=positive({'P':3,'inv':size+2,'pos':size,'dc':size,'us':size,
                               'ds':size,'move':size,'uc':size}[name],w)
    return rows

def evaluate(key,rows,label=None,cube=None):
    dseq,degrees,*_=setup(key)
    stage=key[0]
    f=trial(*dseq)
    h=target(stage,*dseq)
    fstar=f*h
    count=len(degrees)
    size=2*count
    raw=limits[key[1:]]
    caps=dict(zip(dseq,[Q(x,1000) for x in raw[4:7]]))
    ucaps=dict(zip(dseq,[Q(x,1000) for x in raw[7:10]]))
    def phi(*a):return trial(*a)*target(stage,*a)/h
    e=Q(label is None and cube is None)
    p,q,j=label or (0,0,0)

    @cache
    def S(a,b,r):
        if (min(a,b),max(a,b))!=(p,q):return Q(0)
        return Q(C(b-j,b-r)*C(a+b-j-r,b-r))

    @cache
    def T(a,b,i):
        if (min(a,b),max(a,b))!=(p,q):return Q(0)
        return Q(sum((-1)**l*C(a-j,l)*C(b-j,l)*C(j,i-l) for l in range(i+1)))

    @cache
    def M(a,b,i):
        return T(a,b,i)-sum(Q(C(a-l,i-l)*C(b-l,i-l),C(30-2*l,i-l))*M(a,b,l)
                            for l in range(i))

    F=S(dseq[0],dseq[1],0)

    def G(a,c,r):
        x=sum((-1)**i*C(i,r)*T(a,c,i) for i in range(r,a+1))
        return [[S(c,a,r),x],[x,S(a,c,r)]]

    def rest(b):
        assert b in degrees
        v=list(dseq);v.remove(b)
        return v

    def P(b,r):
        assert r in (4,6) and r<=min(rest(b))
        a,c=rest(b)
        d=C(30-b,r)
        n=[C(a,r),C(c,r),d]
        g=G(a,c,r)
        z=sum((-1)**i*C(30-b-i,r-i)*S(b,b,b-i) for i in range(r+1))
        Z=[[T(a,a,r),T(a,c,r),S(b,a,a-r)],
           [T(a,c,r),T(c,c,r),S(b,c,c-r)],
           [S(b,a,a-r),S(b,c,c-r),z]]
        def entry(i,k):
            val=g[i][k] if i<2 and k<2 else F*n[i]*n[k]/d
            return phi(b,r,30-b-r)*val/f-Z[i][k]
        return [[entry(i,k) for k in range(3)] for i in range(3)]

    @cache
    def gram(i,k):
        i,k=sorted((i,k))
        if not i:
            if not k:return 435*e
            if k<=count:return C(degrees[k-1],2)*e
            return 29*degrees[k-count-1]*e/2
        a=degrees[i-1 if i<=count else i-count-1]
        b=degrees[k-1 if k<=count else k-count-1]
        if k<=count:return T(a,b,2)
        if i<=count:return (a-1)*T(a,b,1)/2
        return (28*T(a,b,1)+a*b*e)/4

    @cache
    def moment(i,k,l):
        i,k,l=sorted((i,k,l))
        return gram(k,l) if not i else Q((i,k,l)==cube)

    def local(b):
        a,c=rest(b)
        def idx(i):return degrees.index(i)+1
        def make(fn):
            return [[fn(k,l) for l in range(size)] for k in range(size)]
        I=make(gram)
        U=make(lambda k,l:moment(idx(b),k,l))
        def occ(k,l):
            if b!=degrees[-1]:return moment(count+idx(b),k,l)
            return (I[k][l]-sum(dseq.count(i)*moment(count+idx(i),k,l)
                              for i in degrees[:-1]))/dseq.count(b)
        V=make(occ)
        D=make(lambda k,l:I[k][l]-2*V[k][l]+U[k][l])
        A=G(a,c,2)
        n=[C(a,2),C(c,2)]
        top=[[(A[i][j]-(F-fstar*e)*n[i]*n[j]/C(30-b,2))/fstar for j in range(2)]
             for i in range(2)]
        Y=[[gram(idx(u),i) for i in range(size)] for u in (a,c)]
        J=[x+y for x,y in zip(top,Y)]+[list(x)+y for x,y in zip(zip(*Y),D)]
        out={('inv',b,2):J,('pos',b,2):U,
             ('dc',b):make(lambda k,l:caps[b]*I[k][l]-D[k][l]),
             ('uc',b):make(lambda k,l:ucaps[b]*I[k][l]-U[k][l]),
             ('us',b):make(lambda k,l:(16-b//2)*V[k][l]-U[k][l]),
             ('ds',b):make(lambda k,l:(1+b//2)*(I[k][l]-V[k][l])-D[k][l])}
        for t in set((a,c)):
            alpha=phi(t-2,b+2,30-t-b)/f
            out['move',b,t]=make(lambda k,l:alpha*D[k][l]-moment(idx(t),k,l))
        return out

    matrices={key:B for b in degrees for key,B in local(b).items()}
    score=Q(0)
    for (name,*arg),w in rows.items():
        if name=='one':
            a,=arg
            assert a in degrees
            score+=w*(sum(T(a,b,1) for b in dseq)-a*e)
        elif name=='f':
            a,b=arg
            assert a in rest(b)
            score+=w*(S(a,b,0)-F)
        elif name=='F':
            assert not arg
            score+=w*(F-fstar*e)
        elif name=='tr':
            a,b,r,i=arg
            assert a in rest(b) and i in degrees and r in (2,4,6,8) and r<=min(i,a)
            score+=w*(phi(a-r,b+r,30-a-b)*S(b,i,i-r)-f*T(a,i,r))
        else:
            if name=='P':B=P(*arg)
            elif name=='M':
                l,=arg
                subset=active(degrees,l)
                B=[[M(a,b,l) for b in subset] for a in subset]
            else:B=matrices[name,*arg]
            score+=sum(x*y for r,s in zip(w,B,strict=True) for x,y in zip(r,s,strict=True))
    return score


def verify(key,cert):
    d,v,blocks,coords,cubes=setup(key)
    overlap(key)
    rows=parse(key,cert)
    coeff={t:evaluate(key,rows,cube=t) for t in cubes}
    assert not any(coeff.values()),[(t,w) for t,w in coeff.items() if w]
    values={t:evaluate(key,rows,label=t) for t in coords}
    maxima={b:max(w for t,w in values.items() if t[:2]==b) for b in blocks}
    total=evaluate(key,rows)+sum(maxima.values())
    assert total<0, total
    return total,coeff,values,maxima


if __name__=='__main__':
    data=json.loads(Path(__file__).with_name('weight30.json').read_text())
    assert sorted(data)==sorted(keys)
    for key in keys:
        v,z,w,y=verify(key,data[key])
        print(key,len(data[key]),len(z),len(w),v)
