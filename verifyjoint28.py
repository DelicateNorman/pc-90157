"""Rational certificate for (3,5,6). No optimization or spectral sampling."""
from fractions import Fraction as Q
from math import comb as C
from itertools import combinations_with_replacement as tuples
from functools import cache
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError("run with assertions enabled")

degrees = (6, 10, 12)
caps = {6: Q(3143, 1000), 10: Q(3583, 1000), 12: Q(3673, 1000)}
blocks = list(tuples(degrees, 2))
coords = [(a,b,j) for a,b in blocks for j in range(0,a+1,2 if a==b else 1)]
cubes = list(tuples(range(1,6), 3))


def trial(a,b,c):
    assert a+b+c==28 and all(t>=0 and t%2==0 for t in (a,b,c))
    return Q(C((a+b)//2,a//2)*C((a+c)//2,a//2), C(14,a//2))


f = trial(*degrees)
assert f == Q(168,13)


def overlap():
    sigma=Q(651,1000)
    x,y,z=[Q(i,14-i) for i in (3,5,6)]
    assert Q(1,2)<sigma<1 and sigma**2-sigma+2*x*y*z>0
    x,y,z=[Q(C(i,2),C(14-i,2)) for i in (3,5,6)]
    assert sigma*sigma>x*y and sigma**3>sigma*(x*y+x*z+y*z)+2*x*y*z
    t=3*sigma/(2-sigma)
    for b,h in zip(degrees,(696,561,521)):
        h=Q(h,1000)
        i,j=[a//2 for a in degrees if a!=b]
        u,v=4*h-(t-h)**2,4-(t-h)**2
        assert 0<h<t and u>0 and v>0 and u*u>v*v*Q(i*j,(14-i)*(14-j))
        k=b//2
        d0=Q((k+1)*(14-k),14)
        d=caps[b]
        assert d>1 and (d>=d0 or 4*(k+1)*d*(d-1)>14*k*(d0-1+h*h))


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


def parse(cert):
    rows={}
    for name,*args,w in cert:
        key=(name,*args)
        assert key not in rows and all(type(a)==int for a in args)
        if name in ('one','f','tr','F'):
            assert type(w)==int and (name in ('one','f') or w>=0)
            rows[key]=w
        else:
            rows[key]=positive({'M':3,'P':3,'inv':8,'pos':6,'dc':6,'us':6,
                                'ds':6,'move':6}[name],w)
    return rows


def evaluate(rows,label=None,cube=None):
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
        return T(a,b,i)-sum(Q(C(a-l,i-l)*C(b-l,i-l),C(28-2*l,i-l))*M(a,b,l)
                            for l in range(i))

    F=S(6,10,0)

    def G(a,c,r):
        x=sum((-1)**i*C(i,r)*T(a,c,i) for i in range(r,a+1))
        return [[S(c,a,r),x],[x,S(a,c,r)]]

    def rest(b):
        assert b in degrees
        return [u for u in degrees if u!=b]

    def P(b,r):
        assert r==4
        a,c=rest(b)
        d=C(28-b,r)
        n=[C(a,r),C(c,r),d]
        g=G(a,c,r)
        z=sum((-1)**i*C(28-b-i,r-i)*S(b,b,b-i) for i in range(r+1))
        Z=[[T(a,a,r),T(a,c,r),S(b,a,a-r)],
           [T(a,c,r),T(c,c,r),S(b,c,c-r)],
           [S(b,a,a-r),S(b,c,c-r),z]]
        def entry(i,k):
            val=g[i][k] if i<2 and k<2 else F*n[i]*n[k]/d
            return trial(b,r,28-b-r)*val/f-Z[i][k]
        return [[entry(i,k) for k in range(3)] for i in range(3)]

    @cache
    def gram(i,k):
        i,k=sorted((i,k))
        if not i:
            if not k:return 378*e
            if k<=3:return C(degrees[k-1],2)*e
            return 27*degrees[k-4]*e/2
        a=degrees[i-1 if i<=3 else i-4]
        b=degrees[k-1 if k<=3 else k-4]
        if k<=3:return T(a,b,2)
        if i<=3:return (a-1)*T(a,b,1)/2
        return (26*T(a,b,1)+a*b*e)/4

    @cache
    def moment(i,k,l):
        i,k,l=sorted((i,k,l))
        return gram(k,l) if not i else Q((i,k,l)==cube)

    def local(b):
        a,c=rest(b)
        I,U,V,H=[[[moment(i,k,l) for l in range(6)] for k in range(6)]
                 for i in [0,1+degrees.index(b),4,5]]
        def entry(k,l):
            v=V[k][l] if b==6 else H[k][l] if b==10 else I[k][l]-V[k][l]-H[k][l]
            return v,I[k][l]-2*v+U[k][l]
        B=[[entry(k,l) for l in range(6)] for k in range(6)]
        D=[[x[1] for x in row] for row in B]
        def make(fn):
            return [[fn(I[k][l],U[k][l],*B[k][l]) for l in range(6)] for k in range(6)]
        A=G(a,c,2)
        n=[C(a,2),C(c,2)]
        top=[[(A[i][j]-(F-f*e)*n[i]*n[j]/C(28-b,2))/f for j in range(2)]
             for i in range(2)]
        Y=[[gram(degrees.index(u)+1,i) for i in range(6)] for u in (a,c)]
        J=[x+y for x,y in zip(top,Y)]+[list(x)+y for x,y in zip(zip(*Y),D)]
        out={('inv',b,2):J,('pos',b,2):U,('dc',b):make(lambda x,u,v,d:caps[b]*x-d),
             ('us',b):make(lambda x,u,v,d:(15-b//2)*v-u),
             ('ds',b):make(lambda x,u,v,d:(1+b//2)*(x-v)-d)}
        for t in (a,c):
            alpha=trial(t-2,b+2,28-t-b)/f
            out['move',b,t]=[[alpha*D[k][l]-moment(1+degrees.index(t),k,l)
                               for l in range(6)] for k in range(6)]
        return out

    matrices={key:B for b in degrees for key,B in local(b).items()}
    score=Q(0)
    for (name,*arg),w in rows.items():
        if name=='one':
            a,=arg
            assert a in degrees
            score+=w*(sum(T(a,b,1) for b in degrees)-a*e)
        elif name=='f':
            a,b=arg
            assert a in rest(b)
            score+=w*(S(a,b,0)-F)
        elif name=='F':
            assert not arg
            score+=w*(F-f*e)
        elif name=='tr':
            a,b,r,i=arg
            assert a in rest(b) and i in degrees and r in (2,4,6)
            score+=w*(trial(a-r,b+r,28-a-b)*S(b,i,i-r)-f*T(a,i,r))
        else:
            if name=='P':B=P(*arg)
            elif name=='M':
                l,=arg
                assert 1<=l<=6
                B=[[M(a,b,l) for b in degrees] for a in degrees]
            else:B=matrices[name,*arg]
            score+=sum(x*y for r,s in zip(w,B,strict=True) for x,y in zip(r,s,strict=True))
    return score


def verify(cert):
    overlap()
    rows=parse(cert)
    assert len(rows)==88
    coeff={t:evaluate(rows,cube=t) for t in cubes}
    assert len(coeff)==35 and not any(coeff.values()),coeff
    values={t:evaluate(rows,label=t) for t in coords}
    maxima={b:max(v for t,v in values.items() if t[:2]==b) for b in blocks}
    total=evaluate(rows)+sum(maxima.values())
    assert total<0, total
    return total,coeff,values,maxima


if __name__=='__main__':
    cert=json.loads(Path(__file__).with_name('joint28.json').read_text())
    v,z,w,y=verify(cert)
    print('terms, cubic zeros, weight columns:',len(cert),len(z),len(w))
    print('maximum in each block:',[int(y[b]//1) for b in blocks])
    print('upper bound:',v)
