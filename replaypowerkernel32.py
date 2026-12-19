"""Independent subset generation by Newton's recursion and marked factors."""
from math import comb as C,factorial,lcm
from fractions import Fraction as R
from collections import defaultdict
from itertools import permutations
from functools import cache

COEF=[0,15574696493696,0,-6295348154204,0,762002387370,
      0,-43385281939,0,1346960065,0,-19965434]
DEN=10**13
Z=C(46,16)


def add(out,key,x,*powers):
    if 1 in powers:return
    key=tuple(sorted(key+tuple(p for p in powers if p>2)))
    out[key]+=x*46**powers.count(0)


@cache
def subset(size,k):
    # kth derivative of the elementary symmetric polynomial in exp(d_i t)
    if k==0:return {():C(46,size)}
    if not size:return {}
    out=defaultdict(int)
    for r in range(1,size+1):
        for j in range(k+1):
            if j==1:continue
            a=(-1)**(r-1)*C(k,j)*r**j
            for key,v in subset(size-r,k-j).items():add(out,key,v*a,j)
    for p,v in out.items():
        assert v%size==0
        out[p]=v//size
    return out


def combine(poly):
    out=defaultdict(int)
    for j,c in enumerate(poly):
        if c:
            for key,v in subset(16,j).items():out[key]+=v*c
    return out


def marked(g,k):
    output=defaultdict(int)
    for j,x in enumerate(g):
        if not x:continue
        for a in range(1,17):
            for b in range(1,17-a) if k==2 else (0,):
                sign=(-1)**(a+b-k)
                for i in range(j+1):
                    base=sign*x*C(j,i)*a**i
                    for l in range(j-i+1) if k==2 else (0,):
                        val=base*C(j-i,l)*b**l
                        for key,u in subset(16-a-b,j-i-l).items():
                            output[key,i,l]+=val*u
    return {abc:x for abc,x in output.items() if x}


def norm(h,k):
    out=defaultdict(int)
    for (p,i,j),v in h.items():
        for (q,r,s),u in h.items():
            if k==0:add(out,p+q,v*u)
            if k==1:add(out,p+q,v*u,i+r)
            if k==2:
                add(out,p+q,v*u,i+r,j+s)
                add(out,p+q,-v*u,i+r+j+s)
    return out


def energy(poly):
    return norm({(p,0,0):v for p,v in combine(poly).items() if v},0)


def expression(g):
    t=[0]*(len(g)*2-1)
    for i,u in enumerate(g):
        for j,v in enumerate(g):t[i+j]+=u*v
    f2=combine(t)
    u=energy([0]+g)
    e=energy(g)
    v=norm(marked(g,1),1)
    w=norm(marked(g,2),2)
    out={}
    # Work with sums (not probabilities) on the slice. The incidence
    # singular values squared are C(16-j,k-j) C(46-k-j,16-k).
    for p in set(f2)|set(e)|set(u)|set(v)|set(w):
        A=R(e.get(p,0),Z)
        B=(v.get(p,0)-16*C(45,15)*A)/C(44,15)
        H=(R(w.get(p,0),2)-120*C(44,14)*A-15*C(43,14)*B)/C(42,14)
        J=f2.get(p,0)-A-B-H
        val=R(u.get(p,0)*69,16*Z)-10*A-H*R(115,17)-J*R(115,143)
        if val:out[p]=val/(Z*DEN**2)
    return out


def positive(p):
    # Substitute each variable by +/- u/(1+u). Group identical signed
    # exponent rows, then check monomial coefficients against the bound.
    p=p.copy()
    p[()]-=R(597,2000)+sum(abs(x) for v,x in p.items() if len(v)>4)
    D=lcm(*(v.denominator for v in p.values()))
    terms=defaultdict(int)
    for v,x in p.items():
        if len(v)>4:continue
        for w in permutations([0]*(4-len(v))+[j-2 for j in v]):
            terms[w]+=int(D*x)
    vectors=[[C(20-i,abs(k)-i)*(-1 if k<0 and i%2 else 1)
              if i<=abs(k) else 0 for i in range(21)] for k in range(-20,21)]
    def walk(nodes,items,depth):
        groups=defaultdict(list)
        for exp,c in items.items():groups[exp[:-1]].append((exp[-1],c))
        count=0
        if depth==1:
            for vec in nodes:
                assert sum(vec[i]*c for i,c in groups[()])>0
            return len(nodes)
        for j,vec in enumerate(nodes):
            next_terms={p:sum(vec[i]*c for i,c in expr) for p,expr in groups.items()}
            count+=walk(nodes[:j+1],next_terms,depth-1)
        return count
    return walk(vectors,terms,4)


def approximate(g):
    tau=R(155749,100000)
    d=R(13,4)
    assert d*d>R(16*30,46)
    z=[R(0)]*26
    for i in range(1,26,2):z[i]=(-1)**((i-1)//2)*tau**i/factorial(i)
    for i,x in enumerate(g):z[i]-=R(x,DEN)
    error=(d*tau)**27/factorial(27)
    h=d/64
    for j in range(32):
        a=(2*j+1)*h
        s=sum(abs(sum(z[k]*C(k,i)*a**(k-i) for k in range(i,26)))*h**i for i in range(26))
        assert s+error<R(1,5000)


def verify():
    approximate(COEF)
    p=expression(COEF)
    nodes=positive(p)
    assert nodes==135751
    assert 2*R(2312,10000)**2 < R(597,2000)*(1-R(11,10)*R(231,1000)**2-R(6,5)*R(485,1000))
    print('Newton terms, signed indices',len(p),nodes)
    return p


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    verify()
