"""First-level estimate by symmetric moments and integer Bernstein coefficients."""
from fractions import Fraction as Q
from math import comb, factorial, lcm, floor
from functools import cache
from collections import defaultdict
from itertools import permutations

M,N=46,16
VAR=Q(16,69)
A,C=Q(1,10),Q(6,5)
ETA=Q(231,1000)
LIMIT=Q(597,2000)
ERR=Q(1,5000)
KERNEL=[Q(x,10**13) for x in
        [0,15574696493696,0,-6295348154204,0,762002387370,
         0,-43385281939,0,1346960065,0,-19965434]]


def mul(f,g):
    out=[0]*(len(f)+len(g)-1)
    for j,x in enumerate(f):
        if x:
            for k,y in enumerate(g):out[j+k]+=x*y
    return out


@cache
def cumulant(k):
    if k==1:return (0,1)
    g=cumulant(k-1)
    return tuple(mul([j*g[j] for j in range(1,len(g))],[0,1,-1]))


@cache
def parts(s,k=2):
    if not s:return ((),)
    return tuple((i,)+p for i in range(k,s+1) for p in parts(s-i,i))


@cache
def main_term(p):
    f=[1]
    weight=1
    for j in p:
        f=mul(f,cumulant(j))
        weight*=factorial(j)
    for j in set(p):weight*=factorial(p.count(j))
    return f,weight


def moments(poly,level):
    # One mark uses x_i, two use x_i and x_j symmetrically.
    D=defaultdict(Q)
    pi=[Q(comb(N,j),comb(M,j)) for j in range(26)]
    for k,x in enumerate(poly):
        if not x:continue
        for i in range(k+1) if level else (0,):
            for j in range(min(k-i,i)+1) if level==2 else (0,):
                for p in parts(k-i-j):
                    v,w=main_term(p)
                    for t in (i,j)[:level]:
                        v=mul(v,cumulant(t+1))
                        w*=factorial(t)
                    value=sum(z*f for z,f in zip(pi,v))*factorial(k)/w
                    D[tuple(t for t in p if t>2),i,j]+=x*value
    return D


def square(v,level):
    out=defaultdict(Q)
    def add(p,w,*args):
        if 1 in args:return
        t=tuple(sorted(p+tuple(r for r in args if r>2)))
        out[t]+=w*M**args.count(0)
    terms=list(v.items())
    for h,((p,i,j),x) in enumerate(terms):
        for k in range(h+1):
            (q,r,s),y=terms[k]
            c=x*y*(1+(k!=h))
            if not level:add(p+q,c)
            if level==1:add(p+q,c,i+r)
            if level==2:
                c*=(1+(i!=j))*(1+(r!=s))*Q(1,4)
                add(p+q,c,i+r,j+s)
                add(p+q,c,i+s,j+r)
                add(p+q,-2*c,i+j+r+s)
    return out


def mix(*terms):
    out=defaultdict(Q)
    for w,t in terms:
        for k,c in t.items():out[k]+=w*c
    return dict(out)


def expand(f):
    u=square(moments([0]+f,0),0)
    total={p:x for (p,_,_),x in moments(mul(f,f),0).items()}
    a,b,c=[square(moments(f,i),i) for i in range(3)]
    e1=mix((1/VAR,b),(-N*N/(M*VAR),a))
    k=Q(comb(M-4,N-2),comb(M,N))
    e2=mix((1/k,c),(-Q(comb(N,2)**2,comb(M,2))/k,a),
           (-(N-1)**2*VAR/(M-2)/k,e1))
    v=1/(C*44/M-1)
    w=1/(C*86/M-1)
    return mix((1/VAR,u),(w-1/A,a),(w,e1),(w-v,e2),(-w,total))


def certificate(poly):
    # Symmetrize across four iid draws. Absorb all longer products.
    f=defaultdict(Q)
    for p,y in poly.items():
        if len(p)>4:
            f[(0,0,0,0)]-=abs(y)
            continue
        entries=set(permutations([j-2 for j in p]+[0]*(4-len(p))))
        for k in entries:f[k]+=y/len(entries)
    scale=lcm(*(v.denominator for v in f.values()))
    f={t:int(v*scale) for t,v in f.items() if v}
    assert max(max(t) for t in f)<=20
    size=lcm(*(comb(20,i) for i in range(21)))
    T=[[(-1 if j<0 and i%2 else 1)*comb(abs(j),i)*(size//comb(20,i))
        for i in range(21)] for j in range(-20,21)]
    # Repeatedly convert the first variable. By symmetry, use sorted nodes.
    def step(row,start):
        if len(next(iter(row)))==1:
            return min(sum(v*T[j][i] for (i,),v in row.items()) for j in range(start,41)),41-start
        best=None
        count=0
        for j in range(start,41):
            part=defaultdict(int)
            for indices,value in row.items():
                part[indices[1:]]+=value*T[j][indices[0]]
            low,n=step(part,j)
            count+=n
            if best is None or low<best:best=low
        return best,count
    val,n=step(f,0)
    assert n==comb(44,4)
    low=Q(val,scale*size**4)
    assert low>LIMIT
    return n,floor(10**9*low)


def sine(f):
    tau=Q(155749,100000)
    edge=Q(13,4)
    assert VAR*45<edge**2
    z=[(-1)**(k//2)*tau**k/factorial(k) if k%2 else Q(0) for k in range(28)]
    for i,x in enumerate(f):z[i]-=x
    error=(edge*tau)**29/factorial(29)
    h=edge/16
    for j in range(16):
        a=j*h
        t=[sum(z[k]*comb(k,i)*a**(k-i) for k in range(i,28))*h**i/comb(27,i) for i in range(28)]
        for l in range(28):
            assert abs(sum(comb(l,i)*t[i] for i in range(l+1)))+error<ERR


def verify():
    sine(KERNEL)
    f=expand(KERNEL)
    n,low=certificate(f)
    assert (1-(1+A)*ETA**2-2*(ETA+ERR)**2/LIMIT)/C>Q(485,1000)
    print('power terms, sorted indices, lower billionths',len(f),n,low)
    return f


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    verify()
