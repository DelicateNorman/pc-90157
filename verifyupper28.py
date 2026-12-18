"""Exact staged comparison for the 28-orbital cuts. Use assertions."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement,permutations
from functools import lru_cache
from math import comb as C
from pathlib import Path
import json
from scalar28 import coeff,bern,divide,bounds as previous,phi as f
if not __debug__:raise RuntimeError('use assertions')

bounds={**previous,'356':(651,(696,561,521),(3143,3583,3673)),
                   '455':(556,(591,525,525),(3404,3486,3486))}
# Target triple and lower bound on its ratio.
order='ABCDEFGHIJKL'
triples=['455','356','356','248','257','266','338','446','239','347','356','347']
targets=[1070,1070,1040,1000,1000,1000,1000,1000,1000,1010,1022,1000]
cases="A0 B0 C0 D0 E0 F0 G1 G2 H1 H2 I0 J1 J2 K0 L1 L2".split()
def config(key):
    i=order.index(key[0])
    k=triples[i]
    return i,k,Q(targets[i],1000)

def cap(key,a,b,c):
    # Stages C and later use prior upper bounds.
    i,k,H=config(key)
    assert i>=2
    x,y,z=sorted((a//2,b//2,c//2))
    if x<=1 or x==y==2:return Q(1)
    code=f'{x}{y}{z}'
    return min([Q(107,100)]+[Q(targets[j],1000) for j in range(2,i) if triples[j]==code])

def transfer(key,a,b,c):
    i,k,H=config(key)
    own=sorted([a,b,c])==[2*int(h) for h in k]
    return f(a,b,c)*(1 if i<2 or own else cap(key,a,b,c)/H)

def row_data(name):
    key,raw=name.split('_')
    j,ks,H=config(key)
    sigma,h,d=bounds[ks]
    ds=[2*int(i) for i in ks]
    overlaps=dict(zip(ds,h));D=dict(zip(ds,d))
    b=int(raw);ds.remove(b)
    a,c=ds
    L=2/(f(a,b,c)/transfer(key,a+2,b-2,c)+f(a,b,c)/transfer(key,a,b-2,c+2))
    assert 0<L<2
    K=sum((i//2)*(15-i//2)-14*(1-Q(overlaps[i],1000)**2) for i in ds)/2
    U=Q(0)
    for i in ds:
        k=i//2
        v=Q({2:1858,3:2572,4:3143,5:3557,6:3660,7:3699}[k],1000)
        star=Q(k*(15-k),14)
        assert v>=star or 4*(15-k)*v*(v-1)>=14*(14-k)*(star-1+Q(overlaps[i],1000)**2)
        U+=v/2
    return Q(a+c,4),L,K,U,Q(D[b],1000)

def check(key,coef,stats):
    c,g,h,z,s,v,w,r=coef
    k,L,K,umax,D=row_data(key)
    alpha=(2*k-1)*L/(2*k+1-L)
    beta=(2*k-1)*K/(8*k)
    cut=Q(11,10) if key.startswith("L") else Q(6,5)
    pts=[Q(0),cut,umax]
    if w:
        assert 0<-z/w<cut
        pts.insert(1,-z/w)
    for a,b in zip(pts,pts[1:]):
        branches=[0] if not w else ([-1] if z+w*(a+b)/2<0 else [1,2])
        for mode in branches:
            # Substitute t=T(u)+q*d using the sign of z+w*u
            q={0:0,-1:1/(2-L),1:Q(1,2),2:-1/(2*k-1)}[mode]
            def T(u):return {0:0,-1:(1-L-L*u)/(2-L),1:Q(1,2),2:2*k/(2*k-1)}[mode]
            def A(u):return -h-v*u-q*(z+w*u)
            def B(u):return c+g*u+s*u*u+(z+w*u)*T(u)+(r if a>=cut else 0)
            if not a and mode!=2:assert B(0)<0
            lower=int(mode==2)
            # Test G at the lower bound and derivative there.
            def low(u):return u*u+lower*(A(u)-B(u))
            def der(u):return 2*lower*A(u)-B(u)
            def disc(u):return 4*u*u*A(u)-B(u)**2
            fs=[low,der,A,disc]
            def cap1(u):return 1+alpha*u
            for num,den in [(lambda u:D,lambda u:1),(cap1,lambda u:1),(lambda u:u+beta,lambda u:u)]+([(lambda u:1,lambda u:1)] if mode==1 else []):
                fs.extend([lambda u,n=num,d=den:u*u*d(u)**2+A(u)*n(u)**2-B(u)*n(u)*d(u),
                           lambda u,n=num,d=den:B(u)*d(u)-2*n(u)*A(u)])
            todo=[(a,b,[bern(coeff(fn),a,b) for fn in fs],0)]
            while todo:
                x,y,tests,l=todo.pop()
                ok=[min(v)>=0 for v in tests]
                if ok[0] and ((ok[2] and (ok[1] or ok[3])) or any(
                       ok[i] and (ok[i+1] or max(tests[2])<=0) for i in range(4,len(ok),2))):
                    stats.append(l)
                    continue
                if l>23:raise ValueError(key,mode,float(x),float(y))
                aa,bb=map(list,zip(*[divide(v) for v in tests]))
                todo.extend([(x,(x+y)/2,aa,l+1),((x+y)/2,y,bb,l+1)])


scalar={"G1_16":[-3454,37204037,-3421517,0,27653241,-5884677,0,-24767507],
        "G2_16":[-1529,37570125,-3515953,0,16972141,-3437729,0,7979138],
        "H1_12":[-10928,38942492,-3701865,0,31267711,-7161252,0,-55982036],
        "H2_12":[-3865,39946370,-3961375,0,18161335,-3959038,0,9760270],
        "I0_18":[-715,38674172,-3725973,0,20854061,-4409996,0,0],
        "J1_14":[-8077,41064317,-4140145,0,29470389,-7039156,0,-38907835],
        "J2_14":[-2293,39856645,-3951933,0,17720536,-3827784,0,9367140],
        "K0_6":[864473,24577346,-119028,-3528563,51951777,-40571669,37829821,0],
        "L1_6":[-777567,46541679,-786689,-1615084,48435360,-35445133,11743227,0],
        "L1_8":[-487350,49799540,-2869345,-988092,46301444,-31311111,8425129,0],
        "L1_14":[-12431,40904462,-4094663,12099,29426934,-6886756,-237563,-39498620],
        "L2_14":[-6004,40133100,-3997539,7950,17898542,-3832976,-144443,7888406]}
def vec(k):
    return [Q(x,10**8) for x in scalar[k]]

def pairs(D):
    return list(combinations_with_replacement(D,2))

def levels(key):
    ks=list(map(int,key))
    sg,h,d=bounds[key]
    s=Q(sg,1000)
    p,q,r=[Q(k,14-k) for k in ks]
    assert Q(1,2)<=s<1 and s*s-s+2*p*q*r>=0
    a,b,c=[Q(C(k,2),C(14-k,2)) for k in ks]
    assert s**2>a*b and s**3>s*(a*b+a*c+b*c)+2*a*b*c
    t=3*s/(2-s)
    for i,k in enumerate(ks):
        j,l=ks[i-2],ks[i-1]
        x=Q(h[i],1000)
        # x+2 sqrt((x-r)/(1-r)) > t
        A=4*x-(t-x)**2; B=4-(t-x)**2
        assert 0<x<t and A>0 and B>0 and A*A>B*B*Q(j*l,(14-j)*(14-l))
        H=Q(113,1000) if key=='455' and k==5 else x*x
        D=Q(d[i],1000)
        star=Q((k+1)*(14-k),14)
        assert D>1 and (D>=star or 4*(k+1)*D*(D-1)>=14*k*(star-1+H))
    return True

def prepare(key):
    _,target,_=config(key)
    ks=tuple(map(int,target))
    ds=[2*i for i in ks]
    U=sorted(set(ds))
    cap=dict(zip(ds,[Q(d,1000) for d in bounds[target][2]]))
    lab=[None]+[(i,j,l) for i,j in pairs(U) for l in range(max(0,i+j-28),i+1,2 if i==j else 1)]
    return ks,ds,U,cap,lab


def extra():
    P=Q(113,1000)
    def gap(w):
        b=Q(5,18)*(1-w)-Q(5,9)*w
        v=Q(1,27)*(1-w)+Q(2,9)*w
        return P*(1-v)*(1-b)-v*(1+b)
    c=gap(0);a=(gap(2)-2*gap(1)+c)/2;b=gap(1)-a-c
    assert c>0 and 4*a*c>b*b
    assert P-Q(5,9)*(1-P)>-Q(1,2)

def spectral(key):
    st=[]
    for name in scalar:
        if name[:2]!=key:continue
        coef=vec(name)
        if not coef[6]:assert coef[3]==0
        if key[-1]=='0' or int(name[3:])!=2*int(config(key)[1][-1]):assert coef[7]==0
        assert (2*int(key[1])-3)*coef[-1]>=0
        s=[]
        check(name,coef,s)
        st.append((len(s),max(s)))
    return st


def pd(n,row):
    H=[[0]*n for i in range(n)]
    for (i,j),u in zip(pairs(range(n)),row,strict=True):
        assert type(u)==int
        H[i][j]=H[j][i]=u
    for k in range(1,n+1):
        def term(p):
            x=1
            for i,j in enumerate(p):
                x*=H[i][j]*(-1)**sum(w>j for w in p[:i])
            return x
        assert sum(map(term,permutations(range(k))))>0
    return H

def value(key,terms,label):
    ks,degs,U,D,_=prepare(key)
    e=Q(label is None)
    p,q,j=label or (0,0,0)
    def hit(a,b):
        return min(a,b)==p and max(a,b)==q
    def T(a,b,i):
        if not hit(a,b):return Q(0)
        return Q(sum((-1)**l*C(a-j,l)*C(b-j,l)*C(j,i-l) for l in range(i+1)))
    def S(a,b,r):
        if not hit(a,b):return Q(0)
        return Q(C(b-j,b-r)*C(a+b-j-r,b-r))
    @lru_cache(None)
    def M(a,b,i):
        if not hit(a,b):return Q(0)
        return T(a,b,i)-sum(Q(C(a-l,i-l)*C(b-l,i-l),C(28-2*l,i-l))*M(a,b,l) for l in range(i))
    F=S(degs[0],degs[1],0)
    stage,_,lower=config(key)
    f0=f(*degs)
    base=f0*lower
    def G(a,c,r):
        x=sum((-1)**i*C(i,r)*T(a,c,i) for i in range(r,a+1))
        return [[S(c,a,r),x],[x,S(a,c,r)]]
    def rest(b):
        tmp=degs.copy();tmp.remove(b)
        return tmp
    def P(b,r):
        a,c=rest(b)
        assert 1<=r<=a and r in (1,2,4,6,8)
        d=C(28-b,r)
        u=[C(a,r),C(c,r),d]
        H=G(a,c,r)
        z=sum((-1)**i*C(28-b-i,r-i)*S(b,b,b-i) for i in range(min(b,r)+1))
        Z=[[T(a,a,r),T(a,c,r),S(b,a,a-r)],
           [T(a,c,r),T(c,c,r),S(b,c,c-r)],
           [S(b,a,a-r),S(b,c,c-r),z]]
        A=1 if r==1 else (D[b] if r==2 else f(b,r,28-b-r))
        if stage>=2 and r>2:A*=cap(key,b,r,28-b-r)
        rel=stage<2 and r>2
        def entry(i,k):
            w=Q(u[i]*u[k],d)
            J=(H[i][k]-w*F)/(f0 if rel else base) if i<2 and k<2 else 0
            return A*(J+w*(F/f0 if rel else e))-Z[i][k]
        return [[entry(i,k) for k in range(3)] for i in range(3)]
    def atom(b):
        assert key+'_'+str(b) in scalar
        a,c=rest(b)
        n=Q(C(a,2)+C(c,2),2)
        moments=[378*e,n*e,C(a+c,2)*e,Q(27*(a+c),2)*e,
                 (T(a,a,2)+2*T(a,c,2)+T(c,c,2))/4,
                 (S(b,a,a-2)+S(b,c,c-2))/2,
                 sum((i-1)*(i*e-T(i,b,1)) for i in (a,c))/4,
                 int(key[1])*e]
        return (sum(map(sum,G(a,c,2)))/(4*base)-(F/base-e)*n*n/C(a+c,2)
                -sum(x*y for x,y in zip(vec(key+'_'+str(b)),moments)))
    score=Q(0)
    for name,*arg,w in terms:
        if name in ('P','M'):
            if name=='P':
                B=P(*arg)
            else:
                i,=arg
                assert 1<=i<=10
                I=[a for a in U if i<=min(a,28-a)]
                assert I
                B=[[M(a,b,i) for b in I] for a in I]
            A=pd(len(B),w)
            score+=sum(sum(x*y for x,y in zip(l,r)) for l,r in zip(A,B))
            continue
        assert type(w)==int
        if name not in ('one','f'):assert w>=0
        if name=='one':
            a,=arg
            assert a in U
            v=sum(T(a,b,1) for b in degs)-a*e
        elif name=='f':
            a,b=arg
            assert a in U and b in rest(a)
            v=S(a,b,0)-F
        elif name=='F':v=F-base*e
        elif name=='t':
            a,b,i=arg
            assert a in U and b in U and 0<=i<=min(a,b)
            v=T(a,b,i)
        elif name=='tr':
            a,b,r,i=arg
            assert b in rest(a) and r%2==0 and i in U and 0<r<=min(a,i)
            v=transfer(key,a-r,b+r,28-a-b)*S(b,i,i-r)-f0*T(a,i,r)
        elif name=='diag':
            a,=arg
            assert a in U and 2*a<=28
            v=f(a,a,28-2*a)*(F/f0 if stage<2 else cap(key,a,a,28-2*a)*e)-S(a,a,0)
        elif name=='atom':v=atom(*arg)
        else:raise ValueError(name)
        score+=w*v
    M.cache_clear()
    return score

def verify(cert,verbose=False):
    for k in bounds:levels(k)
    extra()
    assert set(cert)==set(cases)
    out={}
    for key in cases:
        ks,ds,U,D,labels=prepare(key)
        st=spectral(key)
        rows={l:value(key,cert[key],l) for l in labels}
        gap=-rows[None]-sum(max(rows[t] for t in labels[1:] if t[:2]==block) for block in pairs(U))
        if verbose:print(key,len(labels)-1,len(cert[key]),st,gap.numerator//gap.denominator)
        assert gap>0
        out[key]=rows
    return out

if __name__=='__main__':
    verify(json.loads(Path(__file__).with_name('upper28.json').read_text()),True)
