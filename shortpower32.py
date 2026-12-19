"""Marked moments at 41 to 45 pairs, using the earlier degree-11 test."""
from collections import defaultdict
from fractions import Fraction as Q
from math import comb,factorial
from powerkernel32 import KERNEL,mul,cumulant,parts,main_term,mix,sine,certificate
N=16
A,C=Q(1,10),Q(6,5)


def moments(poly,level,M):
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


def square(v,level,M):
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


def expand(f,M):
    VAR=Q(N*(M-N),M*(M-1))
    u=square(moments([0]+f,0,M),0,M)
    total={p:x for (p,_,_),x in moments(mul(f,f),0,M).items()}
    a,b,c=[square(moments(f,i,M),i,M) for i in range(3)]
    e1=mix((1/VAR,b),(-N*N/(M*VAR),a))
    k=Q(comb(M-4,N-2),comb(M,N))
    e2=mix((1/k,c),(-Q(comb(N,2)**2,comb(M,2))/k,a),
           (-(N-1)**2*VAR/(M-2)/k,e1))
    v=1/(C*(M-2)/M-1)
    w=1/(C*(2*M-6)/M-1)
    return mix((1/VAR,u),(w-1/A,a),(w,e1),(w-v,e2),(-w,total))


def verify():
    sine(KERNEL)
    for m in range(41,46):
        assert Q(N*(m-N),m)<Q(13,4)**2
        f=expand(KERNEL,m)
        n,low=certificate(f)
        assert low>306000000
        print('marked',m,len(f),n,low)
    eta=Q(49,200)
    assert (1-(1+A)*eta**2-2*(eta+Q(1,5000))**2/Q(306,1000))/C>Q(9,20)
