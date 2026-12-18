"""Exact verification of the seven triples in reduction28.md, CPython 3.12."""
from pathlib import Path
import json
from itertools import combinations_with_replacement,permutations
from math import comb as C
from fractions import Fraction as Q
from functools import lru_cache
from scalar28 import check,row_data,bounds,phi as f

if not __debug__:raise RuntimeError("enable assertions")
cases={"2391":[18],"2392":[18],"2480":[],"2570":[],"2660":[],
"3381":[16],"3382":[16],"3471":[6,8,14],"3472":[14],"4461":[12],"4462":[12]}
scalar={"2391_18":[-2169,38886870,-3749033,0,27983337,-6208375,0,-18519938],
        "2392_18":[-1006,37764692,-3555442,0,18213882,-3712759,0,7782045],
        "3381_16":[-4072,37219531,-3416861,0,29842247,-6412297,0,-31616869],
        "3382_16":[-1232,37065695,-3423255,0,18058046,-3611669,0,9324175],
        "3471_6":[-948322,47839359,-701887,-1508736,48667783,-35879847,10696112,0],
        "3471_8":[-514636,49903321,-2797089,-987204,46613072,-31675048,8375824,0],
        "3471_14":[-7630,41006051,-4127777,0,29731936,-7095042,0,-39974721],
        "3472_14":[-2224,39794925,-3939657,0,17872184,-3855797,0,9580540],
        "4461_12":[-9342,38980184,-3718015,0,31184491,-7101370,0,-55980032],
        "4462_12":[-3611,39974436,-3967316,0,18790804,-4100255,0,11152973]}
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
        H=x*x
        D=Q(d[i],1000)
        star=Q((k+1)*(14-k),14)
        assert D>1 and (D>=star or 4*(k+1)*D*(D-1)>=14*k*(star-1+H))
    return True

def prepare(key):
    ks=tuple(map(int,key[:3]))
    ds=[2*i for i in ks]
    U=sorted(set(ds))
    cap=dict(zip(ds,[Q(d,1000) for d in bounds[key[:3]][2]]))
    lab=[None]+[(i,j,l) for i,j in pairs(U) for l in range(max(0,i+j-28),i+1,2 if i==j else 1)]
    return ks,ds,U,cap,lab

def scalar_check(case,b):
    key=case+'_'+str(b)
    k,L,K,V,D=row_data(key)
    ks=list(map(int,case[:3]))
    ks.remove(b//2)
    for i in ks:
        d=Q({2:1858,3:2572,4:3143,7:3699}[i],1000)
        star=Q(i*(15-i),14)
        h=Q(bounds[case[:3]][1][list(map(int,case[:3])).index(i)],1000)
        assert d>1 and (d>=star or 4*(15-i)*d*(d-1)>=14*(14-i)*(star-1+h*h))
    coeff=vec(key)
    assert (2*int(case[-1])-3)*coeff[-1]>=0 and 0<L<2 and V>Q(6,5)
    if b!=2*int(case[2]):assert coeff[-1]==0
    assert coeff[6] or coeff[3]==0
    st=[]
    check(key,coeff,st)
    return len(st),max(st)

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
    f0=f(*degs)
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
        def entry(i,k):
            w=Q(u[i]*u[k],d)
            J=(H[i][k]-w*F)/f0 if i<2 and k<2 else 0
            return A*(J+w*(e if r<=2 else F/f0))-Z[i][k]
        return [[entry(i,k) for k in range(3)] for i in range(3)]
    def atom(b):
        assert b in cases[key]
        a,c=rest(b)
        n=Q(C(a,2)+C(c,2),2)
        moments=[378*e,n*e,C(a+c,2)*e,Q(27*(a+c),2)*e,
                 (T(a,a,2)+2*T(a,c,2)+T(c,c,2))/4,
                 (S(b,a,a-2)+S(b,c,c-2))/2,
                 sum((i-1)*(i*e-T(i,b,1)) for i in (a,c))/4,
                 int(key[3])*e]
        return (sum(map(sum,G(a,c,2)))/(4*f0)-(F/f0-e)*n*n/C(a+c,2)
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
        elif name=='F':v=F-f0*e
        elif name=='t':
            a,b,i=arg
            assert a in U and b in U and 0<=i<=min(a,b)
            v=T(a,b,i)
        elif name=='tr':
            a,b,r,i=arg
            assert b in rest(a) and r%2==0 and i in U and 0<r<=min(a,i)
            v=f(a-r,b+r,28-a-b)*S(b,i,i-r)-f0*T(a,i,r)
        elif name=='diag':
            a,=arg
            assert a in U and 2*a<=28
            v=f(a,a,28-2*a)*F/f0-S(a,a,0)
        elif name=='atom':v=atom(*arg)
        else:raise ValueError(name)
        score+=w*v
    M.cache_clear()
    return score

def verify(cert,verbose=False):
    for k in bounds:levels(k)
    assert set(cert)==set(cases)
    out={}
    for key in cases:
        ks,ds,U,D,labels=prepare(key)
        st=[scalar_check(key,b) for b in cases[key]]
        rows={l:value(key,cert[key],l) for l in labels}
        gap=-rows[None]-sum(max(rows[t] for t in labels[1:] if t[:2]==block) for block in pairs(U))
        if verbose:print(key,len(labels)-1,len(cert[key]),st,gap.numerator//gap.denominator)
        assert gap>0
        out[key]=rows
    return out

if __name__=='__main__':
    verify(json.loads(Path(__file__).with_name('reduction28.json').read_text()),True)
