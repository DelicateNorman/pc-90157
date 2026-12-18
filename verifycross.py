"""Exact certificate verifier for joint and rectangular projections."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement as tuples
from functools import cache
from math import comb as C
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError('enable assertions')


def cases(m):
    return [(a,b,m-a-b) for a in range(2,m//3+1)
            for b in range(max(3,a),1+(m-a)//2) if a!=m-a-b]


def factor(*degrees):
    return {(10,22,22):Q(1003,1000),(16,18,20):Q(101,100)}.get(tuple(sorted(degrees)),Q(1))


def weighted(a,b,c):
    return factor(a,b,c)*trial(a,b,c)


def trial(a,b,c):
    assert all(t>=0 and t%2==0 for t in (a,b,c))
    return Q(C((a+b)//2,a//2)*C((a+c)//2,a//2), C((a+b+c)//2,a//2))


@cache
def setup(ks):
    m=sum(ks)
    assert ks in cases(m)
    d=tuple(2*i for i in ks)
    v=sorted(set(d))
    blocks=list(tuples(v,2))
    coords=[(a,b,j) for a,b in blocks for j in range(max(0,a+b-2*m),a+1)
            if a!=b or j%2==0]
    cubes=list(tuples(range(1,2*len(v)),3))
    return d,v,blocks,coords,cubes


def overlap(ks,raw):
    m=sum(ks)
    assert len(raw)==10 and all(type(x)==int for x in raw)
    for i in (0,1):
        if ks[i]==ks[i+1]:
            assert all(raw[i+j]==raw[i+j+1] for j in (1,4,7))
    sigma=Q(raw[0],1000)
    x,y,z=[Q(i,m-i) for i in ks]
    assert Q(1,2)<sigma<1 and sigma**2-sigma+2*x*y*z>=0
    x,y,z=[Q(C(i,2),C(m-i,2)) for i in ks]
    assert sigma*sigma>x*y and sigma**3>sigma*(x*y+x*z+y*z)+2*x*y*z
    t=3*sigma/(2-sigma)
    for pos,b in enumerate(ks):
        h=Q(raw[pos+1],1000)
        i,j=ks[pos-2],ks[pos-1]
        u,v=4*h-(t-h)**2,4-(t-h)**2
        assert 0<h<t and u>0 and v>0 and u*u>v*v*Q(i*j,(m-i)*(m-j))
        for k,ix in [(b,4),(m-b,7)]:
            d0=Q((k+1)*(m-k),m)
            d=Q(raw[pos+ix],1000)
            assert d>1
            if d>=d0 or 4*(k+1)*d*(d-1)>=m*k*(d0-1+h*h):continue
            L2=m*(d0-1+h*h)/d
            J2=k*(1-d/(k+1))
            assert 0<=4*(k+1)**2*J2<=k*k*L2 and L2*J2<k*k


def active(v,i,N):
    return [a for a in v if i<=min(a,N-a)]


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


def parse(ks,cert):
    d,v,*_=setup(ks)
    size=2*len(v)
    rows={}
    for name,*args,w in cert:
        ix=(name,*args)
        assert ix not in rows and all(type(a)==int for a in args)
        if name in ('one','f','zero','lost','tail','res','tr','F','trans'):
            assert type(w)==int and (name in ('one','f','zero') or w>=0)
            rows[ix]=w
        elif name=='M':
            i,=args
            assert 1<=i<=(18 if sum(d) in (52,54) else 16) and active(v,i,sum(d))
            rows[ix]=positive(len(active(v,i,sum(d))),w)
        else:
            rows[ix]=positive({'P':3,'mean':size,'inv':size+2,'pos':size,'dc':size,'us':size,
                               'ds':size,'move':size,'uc':size}[name],w)
    return rows

def evaluate(ks,raw,rows,label=None,cube=None,*,tangent=False):
    dseq,degrees,*_=setup(ks)
    N=sum(dseq)
    f=trial(*dseq)
    # The separate (5,11,11) test uses unit weights. Its transfers
    # avoid (8,9,10); the original weighted list lacks a mean row.
    unweighted=ks==(5,11,11) and ('mean',) in rows
    if tangent:
        assert ks==(8,9,10) and raw[:4]==[549,578,542,512]
        assert {('mean',),('tail',435),('res',435)}<=rows.keys()
    price=trial if unweighted or tangent else weighted
    target=price(*dseq)
    count=len(degrees)
    size=2*count
    caps=dict(zip(dseq,[Q(x,1000) for x in raw[4:7]]))
    ucaps=dict(zip(dseq,[Q(x,1000) for x in raw[7:10]]))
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
        return T(a,b,i)-sum(Q(C(a-l,i-l)*C(b-l,i-l),C(N-2*l,i-l))*M(a,b,l)
                            for l in range(i))

    @cache
    def transition(a,b,i):
        if (a,b)!=(p,q):return Q(0)
        return T(a,b,i)-sum(Q(C(l,i)**2,C(N-a-b+2*l,l-i))*transition(a,b,l)
                            for l in range(i+1,a+1))

    F=S(dseq[0],dseq[1],0)

    def G(a,c,r):
        x=sum((-1)**i*C(i,r)*T(a,c,i) for i in range(r,a+1))
        return [[S(c,a,r),x],[x,S(a,c,r)]]

    def rest(b):
        assert b in degrees
        v=list(dseq);v.remove(b)
        return v

    def P(b,r):
        assert r in (4,6,8) and r<=min(rest(b))
        a,c=rest(b)
        d=C(N-b,r)
        n=[C(a,r),C(c,r),d]
        g=G(a,c,r)
        z=sum((-1)**i*C(N-b-i,r-i)*S(b,b,b-i) for i in range(min(b,r)+1))
        Z=[[T(a,a,r),T(a,c,r),S(b,a,a-r)],
           [T(a,c,r),T(c,c,r),S(b,c,c-r)],
           [S(b,a,a-r),S(b,c,c-r),z]]
        def entry(i,k):
            val=g[i][k] if i<2 and k<2 else F*n[i]*n[k]/d
            return price(b,r,N-b-r)*val/target-Z[i][k]
        return [[entry(i,k) for k in range(3)] for i in range(3)]

    @cache
    def gram(i,k):
        i,k=sorted((i,k))
        if not i:
            if not k:return C(N,2)*e
            if k<=count:return C(degrees[k-1],2)*e
            return (N-1)*degrees[k-count-1]*e/2
        a=degrees[i-1 if i<=count else i-count-1]
        b=degrees[k-1 if k<=count else k-count-1]
        if k<=count:return T(a,b,2)
        if i<=count:return (a-1)*T(a,b,1)/2
        return ((N-2)*T(a,b,1)+a*b*e)/4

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
        top=[[(A[i][j]-(F-target*e)*n[i]*n[j]/C(N-b,2))/target for j in range(2)]
             for i in range(2)]
        Y=[[gram(idx(u),i) for i in range(size)] for u in (a,c)]
        J=[x+y for x,y in zip(top,Y)]+[list(x)+y for x,y in zip(zip(*Y),D)]
        out={('inv',b,2):J,('pos',b,2):U,
             ('dc',b):make(lambda k,l:caps[b]*I[k][l]-D[k][l]),
             ('uc',b):make(lambda k,l:ucaps[b]*I[k][l]-U[k][l]),
             ('us',b):make(lambda k,l:(N//2+1-b//2)*V[k][l]-U[k][l]),
             ('ds',b):make(lambda k,l:(1+b//2)*(I[k][l]-V[k][l])-D[k][l])}
        for t in set((a,c)):
            alpha=price(t-2,b+2,N-t-b)/target
            out['move',b,t]=make(lambda k,l:alpha*D[k][l]-moment(idx(t),k,l))
        return out

    matrices={key:B for b in degrees for key,B in local(b).items()}
    def loss(i):
        assert ks in ((7,7,9),(6,7,10)) and i==14 and overlap_bound()
        v=[1,1,0,-2] if ks==(7,7,9) else [1,0,1,0,0,-2]
        B=v.copy();B[0]-=Q(47,100)
        L=[-a for a in v];L[0]+=3
        H=Q(5288,1000) if ks==(7,7,9) else Q(5348,1000)
        if ks==(6,7,10):assert caps[14]<=H
        return sum(B[t]*B[u]*L[w]*moment(t,u,w)
                   for t in range(size) for u in range(size) for w in range(size))+(H-Q(47,100))**2*(H-3)*e

    if ('mean',) in rows:
        if tangent:
            from tangent54 import check as boxes,H,xi
            assert boxes()
        elif unweighted:
            from variance54 import check as variance,H,xi
            assert variance()
        elif N==48:
            from mean48 import check,H,xi
        else:
            from mean52 import check,PARAM,XI
            assert N in (50,52,54) and ks in PARAM
            xi=XI[N//2]
            H=Q(PARAM[ks][1],1000)
        if not unweighted and not tangent:assert check(ks,*raw[:4])
        v=[Q(1,3)]+[Q(dseq.count(a),3) for a in degrees]+[Q(0)]*(count-1)
        def moment3(i,j,L):
            return sum(c*moment(i,j,l) for l,c in enumerate(L))
        W=[-c for c in v];W[0]+=H
        matrices['mean',]=[[moment3(i,j,W) for i in range(size)] for j in range(size)]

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
            score+=w*(F-target*e)
        elif name=='res':
            assert N==54 and ('mean',) in rows
            h,=arg
            assert h==435
            h=Q(h,1000)
            B=v.copy();B[0]-=h
            n=C(N,2)*e
            mass=moment3(0,0,v)
            S2=sum(B[j]*B[i]*gram(i,j) for i in range(size) for j in range(size))
            val=mass-2*n/3+Q(1,9)/h**2*(2*h*n-mass+S2/xi-(H-h)**2*(1/xi-1/H)*e)
            top=sum(matrices['inv',b,2][i][j] for b in dseq
                    for i in range(2) for j in range(2))/12
            score+=w*(top-val)
        elif name=='tail':
            assert ('mean',) in rows
            h,=arg
            assert h in ((420,435) if N==48 else (435,))
            h=Q(h,1000)
            B=v.copy();B[0]-=h
            L=[-z for z in v];L[0]+=xi
            score+=w*(sum(B[i]*B[j]*moment3(i,j,L) for i in range(size)
                       for j in range(size))+(H-h)**2*(H-xi)*e)
        elif name=='lost':
            score+=w*loss(*arg)
        elif name=='zero':
            a,=arg
            b=dseq[2]
            assert dseq[0]==dseq[1]==a<b
            score+=w*transition(a,b,a-1)
        elif name=='trans':
            a,b,i=arg
            assert a in degrees and b in degrees and a<b and 0<=i<=a
            score+=w*transition(a,b,i)
        elif name=='tr':
            a,b,r,i=arg
            assert a in rest(b) and i in degrees and r in (2,4,6,8,10) and r<=min(i,a)
            score+=w*f*(price(a-r,b+r,N-a-b)*S(b,i,i-r)/target-T(a,i,r))
        else:
            if name=='P':B=P(*arg)
            elif name=='M':
                l,=arg
                subset=active(degrees,l,N)
                B=[[M(a,b,l) for b in subset] for a in subset]
            else:B=matrices[name,*arg]
            score+=sum(x*y for r,s in zip(w,B,strict=True) for x,y in zip(r,s,strict=True))
    return score



def verify(ks,raw,cert,*,tangent=False):
    d,v,blocks,coords,cubes=setup(ks)
    overlap(ks,raw)
    rows=parse(ks,cert)
    coeff={t:evaluate(ks,raw,rows,cube=t,tangent=tangent) for t in cubes}
    assert not any(coeff.values()),[(t,w) for t,w in coeff.items() if w]
    values={t:evaluate(ks,raw,rows,label=t,tangent=tangent) for t in coords}
    maxima={b:max(w for t,w in values.items() if t[:2]==b) for b in blocks}
    total=evaluate(ks,raw,rows,tangent=tangent)+sum(maxima.values())
    assert total<0,total
    return total,coeff,values,maxima

@cache
def overlap_bound():
    # Stronger exclusion at the doubled position.
    def gap(w):
        b=(1-w)*Q(7,40)-w*Q(7,16)
        v=Q(9,32)*(w+(1-w)*Q(48,195))
        return Q(9,50)*(1-b)*(1-v)-v*(1+b)
    z=gap(0);a=(gap(2)-2*gap(1)+z)/2;b=gap(1)-a-z
    assert z>0 and 4*a*z>b*b
    H=Q(5288,1000)
    L2=23*(Q(128,23)-1+Q(9,50))/H
    J2=7*(1-H/8)
    assert 4*64*J2<=49*L2 and L2*J2<49
    # Coordinate inequality at d=3 and all larger d.
    assert 4*212*198>234**2
    # Expand the constant cubic at 3/5 with squared remainder on [0,1].
    x=Q(3,5)
    p=400*x**3+280*x*x-801*x+297
    q=1200*x*x+560*x-801
    assert p>0 and q*q<4*(280+800*x)*p
    for D in (2,4):
        e=Q(11*D,100)
        def c(i):return 1-Q(2*(i+1),i*(17+i))
        def B(n):
            v=[Q(0)]*(n//2+2)
            for i in range(n//2,0,-1):
                assert c(i)>0
                v[i]=1+c(i)*v[i+1]+(n-2*i)*e/i
            return v
        A=B(13);U=B(14)
        for j in range(16):
            y=4+D+Q(j*D,8)
            t=Q((j+1)*D,8)
            for i in (1,2):
                assert y>0
                t*=A[i]/y
                y=(y-1-t/i)/c(i)
            assert y>U[3]
    def cost(x):return (x-Q(47,100))**2*(x-3)
    assert 3*cost(4)<cost(H) and cost(5)<cost(H)
    return True

def run():
    data=json.loads(Path(__file__).with_name('cross42.json').read_text())
    assert set(data)=={'-'.join(map(str,k)) for m in range(15,22) for k in cases(m)}
    for m in range(15,22):
        out=[]
        for ks in cases(m):
            raw,cert=data['-'.join(map(str,ks))]
            bound,z,vals,_=verify(ks,raw,cert)
            out.append((len(cert),len(z),len(vals),-bound))
        a,b,c,gap=zip(*out)
        print(m,len(out),sum(a),sum(b),sum(c),min(gap)//10**15,flush=True)


if __name__=='__main__':
    run()
