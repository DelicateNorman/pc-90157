"""Independent active comparison by direct raising and elimination from the other end."""
from functools import lru_cache
from itertools import product
from math import comb, factorial, isqrt, prod
from pathlib import Path
import gzip,json
try:
    from gmpy2 import mpq as Rat
except ImportError:
    from fractions import Fraction as Rat

def root(z,up):
    return Rat(isqrt(int(z*2**122))+int(up),2**61)
def sphere(dim,*degrees):
    assert sum(degrees)==dim
    return Rat(prod(factorial(dim-u) for u in degrees),factorial(dim)*prod(factorial(u) for u in degrees))
def ext(b,deg):
    assert sum(deg)==2*b
    if any(j<=1 for j in deg):return 1
    if any(j%2 for j in deg):
        if 2 in deg:return sphere(b-1,*(j//2 for j in deg))
        return sphere(b+1,*((j+1)//2 for j in deg))
    return sphere(b,*(j//2 for j in deg))
def basis(b):
    return [(slot,l,flag) for flag in [0,1] for l in range(2*b+1)
            if flag or l%2==0 for slot in (0,1)]
def num(b,slot,l,flag):
    return slot*(3*b+2)+(0 if not flag else b+1 if l%2 else 2*b+1)+l//2
@lru_cache(None)
def weights(b):
    S=basis(b)
    S.sort(key=lambda t:num(b,*t))
    # Part 0: active-paired short. Part 1: active-paired complement of the 32-form.
    q=len(S)//2;n=43-b;trial=sphere(43,8,8,27)
    terms=[]
    for h,(a,i,e) in enumerate(S[:q]):
        for t,(c,j,d) in enumerate(S):
            if e!=d or (i+j)%2:continue
            l=j-i if c else i+j
            if not 0<=l<=2*b:continue
            measure=ext(b,[i,2*b-j,l] if c else [i,j,2*b-l])
            r=8-l//2 if c else 27-b+l//2
            values=[]
            for u in range((1 if i%2 else 2) if e else 0,n+1 if e else 1,2):
                s=(16-i-u)//2
                if s<0 or r+s>n-u:continue
                val=Rat(comb(n-u,r+s)*comb(r+s,r)**2,comb(n,r)*comb(n-u,s))
                values.append(val)
            assert values and max(values)==values[0]
            terms.append((h,t,l//2+(1-c)*(b+1),root(max(values)*measure/trial,True)))
    return S,terms
def positive(M):
    p=0
    for i in reversed(range(len(M))):
        x=M[i][i]
        assert x>0
        p+=1
        row=[j for j in range(i) if M[i][j]]
        for s in row:
            z=M[i][s]/x
            for t in row:
                if t>s:break
                M[s][t]-=z*M[i][t]
    return p
def replay(b,lim,t,records):
    S,c=weights(b)
    assert all(type(u) is int for u in [b,lim,t]) and b in (3,4,5)
    assert all(num(b,*v)==i for i,v in enumerate(S))
    P=2*(b+1);n=43-b
    costs=(Rat(476,1000),Rat(2255,10000))
    senses=[[root(Rat(comb(n,r-i),comb(43,r)),False) for i in (0,1)] for r in (8,16)]
    g0=[]
    for i,(a,j,h) in enumerate(S):
        r=16-Rat(j,2)
        u=(1 if j%2 else 2)*h
        g0.append(r*(n+1-r)-Rat(u*(2*n+2-u),4)+Rat(t*(43*j-32*b),8600))
    stack=[[(0,10**8)]*P]
    hits=empty=cnt=0
    for rec in records:
        assert all(type(i) is int for i in rec)
        region=stack.pop()
        if len(rec)==2:
            pos,j=rec
            assert pos in range(P)
            low,hi=region[pos]
            assert low<j<hi
            for s in ((j,hi),(low,j)):
                ch=region.copy();ch[pos]=s;stack.append(ch)
            continue
        assert len(rec)==3*P+7 and min(rec[4:])>=0
        mode,L,R,d,o=rec[:5]
        assert mode in (0,1)
        B=rec[5:5+P]
        k=rec[5+P:7+P]
        y,z=rec[-2*P:-P],rec[-P:]
        scale=10**11*mode
        # Signed quadratic form. All off diagonal coefficients are nonpositive.
        base=scale*(385-Rat(lim,100))+L+R+sum(x*s for x,s in zip(k,costs))
        M=[[Rat(0) for _ in S] for _ in S]
        for i,(a,j,h) in enumerate(S):
            if a:value=R+scale*(385-g0[i])+Rat(j*d,2)+o*(j%2)
            else:value=L-j*d-2*o*(j%2)
            if not h:
                index=a*(b+1)+j//2
                l,r=region[index]
                total=B[index]
                if j<=2:total+=k[a]*senses[a][j//2]
                delta=Rat(10**8,l+r)*total
                value+=y[index]-z[index]+delta
                base+=Rat(y[index]*r*r-z[index]*l*l,10**16)-delta*Rat(l*r,10**16)
            M[i][i]=value
        for i,j,pos,x in c:
            M[max(i,j)][min(i,j)]-=B[pos]*x/(1+(i!=j))
        assert base<0
        cnt+=positive(M)
        hits+=1;empty+=1-mode
    assert not stack
    return hits,empty,cnt

LIST=[(3,37568,550),(4,36070,375),(4,36080,460),(4,36085,352),(5,34755,400)]
def sectors():
    with gzip.open(Path(__file__).with_name("sectors86.jsonl.gz")) as f:
        for key,record in zip(LIST,map(json.loads,f),strict=True):
            assert tuple(record[:3])==key
            print('replay active',*key,*replay(*record))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    sectors()
