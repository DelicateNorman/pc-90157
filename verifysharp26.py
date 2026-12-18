"""Exact verification of the ten cases in sharp26.md, CPython 3.12."""
from pathlib import Path
import json
from itertools import combinations_with_replacement,permutations
from math import comb as C
from fractions import Fraction as Q
from functools import lru_cache
from scalar26 import check,params

if not __debug__:raise RuntimeError("enable assertions")
cases="2380 2470 2560 3371 3372 3461 3462 3552 4451 4452".split()
# sigma*1000, h*100 (three entries), upper creation bounds times 1000.
bounds={
"238":(775,(79,71,58),(2540,3060,3390)),
"247":(748,(80,64,56),(2540,3280,3470)),
"256":(735,(80,60,57),(2540,3420,3480)),
"337":(700,(69,69,52),(3050,3050,3450)),
"346":(647,(68,60,51),(3040,3260,3450)),
"355":(625,(68,54,54),(3040,3292,3292)),
"445":(556,(57,57,51),(3240,3240,3380))}
scalar={"3371":[-749,3663058,-330397,0,3129997,-665707,0,-3036680],
        "3372":[-469,3663611,-333950,0,1932207,-384783,0,965793],
        "3461":[-1585,4026227,-394907,0,3188016,-758226,0,-4037364],
        "3462":[-607,3968079,-391048,0,1936515,-419902,0,998846],
        "3552":[17347,639406,-210258,-74329,5700582,-4360308,5863526,0],
        "4451":[-1489,3889964,-369271,0,3091304,-701899,0,-4309520],
        "4452":[-864,3986631,-393403,0,2052380,-451483,0,1202644]}
def vec(k):
    return [Q(x,10**7) for x in scalar[k]]

def f(a,b,c):
    # actual degrees
    assert a+b+c==26 and all(i>=0 and i%2==0 for i in (a,b,c))
    u,v,w=a//2,b//2,c//2
    return Q(C(u+v,u)*C(u+w,u),C(13,u))
def pairs(D):
    return list(combinations_with_replacement(D,2))

def levels(key):
    ks=list(map(int,key))
    sg,h,d=bounds[key]
    s=Q(sg,1000)
    p,q,r=[Q(k,13-k) for k in ks]
    assert Q(1,2)<=s<1 and s*s-s+2*p*q*r>=0
    a,b,c=[Q(C(k,2),C(13-k,2)) for k in ks]
    assert s**2>a*b and s**3>s*(a*b+a*c+b*c)+2*a*b*c
    t=3*s/(2-s)
    for i,k in enumerate(ks):
        j,l=ks[i-2],ks[i-1]
        x=Q(h[i],100)
        # x+2 sqrt((x-r)/(1-r)) > t
        A=4*x-(t-x)**2; B=4-(t-x)**2
        assert 0<x<t and A>0 and B>0 and A*A>B*B*Q(j*l,(13-j)*(13-l))
        H=Q(23,250) if key=='355' and k==5 else x*x
        D=Q(d[i],1000)
        star=Q((k+1)*(13-k),13)
        assert D>1 and (D>=star or 4*(k+1)*D*(D-1)>=13*k*(star-1+H))
    return True

def extra():
    # For the repeated five slot.
    P=Q(23,250)
    def gap(w):
        b=Q(5,14)*(1-w)-Q(5,8)*w
        v=Q(1,42)*(1-w)+Q(3,16)*w
        return P*(1-v)*(1-b)-v*(1+b)
    c=gap(0);a=(gap(2)-2*gap(1)+c)/2;b=gap(1)-a-c
    assert c>0 and 4*a*c>b*b
    assert P-Q(5,8)*(1-P)>-Q(1,2)
    U=Q(3262,1000)
    assert 4*9*U*(U-1)>13*8*(Q(45,13)-1+P)

def prepare(key):
    ks=tuple(map(int,key[:3]))
    ds=[2*i for i in ks]
    U=sorted(set(ds))
    cap=dict(zip(ds,[Q(d,1000) for d in bounds[key[:3]][2]]))
    lab=[None]+[(i,j,l) for i,j in pairs(U) for l in range(max(0,i+j-26),i+1,2 if i==j else 1)]
    return ks,ds,U,cap,lab

def scalar_check(key):
    ks,degs,U,cap,_=prepare(key)
    b=6 if key=='3552' else degs[-1]
    other=degs.copy()
    other.remove(b)
    a,c=other
    h=dict(zip(degs,bounds[key[:3]][1]))
    def k0(i):
        w=Q(23,250) if key=='3552' else Q(h[i],100)**2
        return (i//2)*(14-i//2)-13*(1-w)
    K=(k0(a)+k0(c))/2
    L=2/(f(a,b,c)/f(a+2,b-2,c)+f(a,b,c)/f(a,b-2,c+2))
    V=Q(3262,1000) if key=='3552' else Q(a*(28-a)+c*(28-c),104)
    assert params[ks]==(L,K,V) and L<2
    coef=vec(key)
    assert (int(key[3])*2-3)*coef[-1]>=0
    assert key=='3552' or (coef[3]==coef[6]==0)
    assert key!='3552' or coef[-1]==0
    stats=[]
    check(ks,coef,L,K,V,stats)
    return len(stats),max(stats)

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
        return T(a,b,i)-sum(Q(C(a-l,i-l)*C(b-l,i-l),C(26-2*l,i-l))*M(a,b,l) for l in range(i))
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
        assert 1<=r<=a and r in (1,2,4,6)
        d=C(26-b,r)
        u=[C(a,r),C(c,r),d]
        H=G(a,c,r)
        z=sum((-1)**i*C(26-b-i,r-i)*S(b,b,b-i) for i in range(min(b,r)+1))
        Z=[[T(a,a,r),T(a,c,r),S(b,a,a-r)],
           [T(a,c,r),T(c,c,r),S(b,c,c-r)],
           [S(b,a,a-r),S(b,c,c-r),z]]
        A=1 if r==1 else (D[b] if r==2 else f(b,r,26-b-r))
        def entry(i,k):
            w=Q(u[i]*u[k],d)
            J=(H[i][k]-w*F)/f0 if i<2 and k<2 else 0
            return A*(J+w*(e if r<=2 else F/f0))-Z[i][k]
        return [[entry(i,k) for k in range(3)] for i in range(3)]
    def atom():
        b=6 if key=='3552' else degs[-1]
        a,c=rest(b)
        n=Q(C(a,2)+C(c,2),2)
        moments=[325*e,n*e,C(a+c,2)*e,Q(25*(a+c),2)*e,
                 (T(a,a,2)+2*T(a,c,2)+T(c,c,2))/4,
                 (S(b,a,a-2)+S(b,c,c-2))/2,
                 sum((i-1)*(i*e-T(i,b,1)) for i in (a,c))/4,
                 int(key[3])*e]
        return (sum(map(sum,G(a,c,2)))/(4*f0)-(F/f0-e)*n*n/C(a+c,2)
                -sum(x*y for x,y in zip(vec(key),moments)))
    score=Q(0)
    for name,*arg,w in terms:
        if name in ('P','M'):
            if name=='P':
                B=P(*arg)
            else:
                i,=arg
                assert 1<=i<=8
                I=[a for a in U if i<=min(a,26-a)]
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
            v=f(a-r,b+r,26-a-b)*S(b,i,i-r)-f0*T(a,i,r)
        elif name=='diag':
            a,=arg
            assert a in U and 2*a<=26
            v=f(a,a,26-2*a)*F/f0-S(a,a,0)
        elif name=='atom':v=atom()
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
        st=scalar_check(key) if key in scalar else None
        rows={l:value(key,cert[key],l) for l in labels}
        gap=-rows[None]-sum(max(rows[t] for t in labels[1:] if t[:2]==block) for block in pairs(U))
        if verbose:print(key,len(labels)-1,len(cert[key]),st,gap.numerator//gap.denominator)
        assert gap>0
        out[key]=rows
    return out

if __name__=='__main__':
    verify(json.loads(Path(__file__).with_name('sharp26.json').read_text()),True)
