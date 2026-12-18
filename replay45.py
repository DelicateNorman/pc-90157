"""Independent, standard-library replay in transfer weights and self purities."""
from fractions import Fraction as R
from functools import cache
from itertools import permutations
from math import comb as C, prod
from pathlib import Path
import json


def choose(n,h):
    return C(n,h) if n>=0 else (-1)**h*C(h-1-n,h)


class Sum(dict):
    def __add__(self,x):
        w=Sum(self)
        if x:
            for i,c in x.items():w[i]=w.get(i,0)+c
        return w
    __radd__=__add__

    def __mul__(self,x):
        return Sum((i,c*x) for i,c in self.items())
    __rmul__=__mul__

    def __sub__(self,x):return self+x*(-1)


unit=Sum({():1})


def alternate(m,parameters=None):
    r,k=4,5
    small=m<320
    n=2*m
    c=(r,k,m-r-k)
    b=tuple(2*i for i in c)



    @cache
    def W(i,j,s):
        i,j=sorted((i,j))
        assert i!=j
        if s==0:return unit-sum(W(i,j,t) for t in range(1,b[i]+1))
        return Sum({(i,j,s):1})

    @cache
    def T(i,j,h):
        i,j=sorted((i,j))
        if i==j:
            t=min(h,b[i]-h)
            return Sum({(i,t):1}) if t else unit
        return sum(W(i,j,s)*sum((-1)**t*C(b[i]-s,t)*C(b[j]-s,t)*C(s,h-t)
                               for t in range(h+1)) for s in range(b[i]+1))

    def transfer(i,j,h,cross=False):
        # Remove h from i; cross uses both removals.
        a,d=b[i],b[j]
        if i==j:
            return sum(T(i,j,s)*((-1)**s*C(s if cross else a-s,h)) for s in range(a+1))
        return sum(W(i,j,s)*(C(a-s,h-s)*C(a+d-s-h,a-s if cross else d-s)
                              *((-1)**s if cross else 1)) for s in range(h+1))

    def Q(i,j,h):
        return sum(T(i,j,s)*R((-1)**(s-h)*C(s,h)**2,C(n-b[i]-b[j]+s+h+1,s-h))
                   for s in range(h,b[i]+1))

    @cache
    def M(i,j,h):
        return sum(T(i,j,h-s)*R((-1)**s*C(b[i]-h+s,s)*C(b[j]-h+s,s),
                               C(n-2*h+s+1,s)) for s in range(h+1))

    def compression(i,j,h):
        def q(v):return C(c[v],h//2)*C(m-c[v],h//2)
        return sum(M(a,z,h)*R(x*y,q(0)**2)
                   for a,x in ((0,-q(i)),(i,q(0))) for z,y in ((0,-q(j)),(j,q(0))))

    f=R(C(r+k,k)*C(m-r,k),C(m,k))
    F=transfer(1,0,0)
    gap=F-unit*f

    def gram(a,h,x,y,z):
        i,j=sorted(set(range(3))-{a})
        p=m-c[a]
        upper=transfer(i,j,h)*(x*x)+transfer(j,i,h)*(y*y)+transfer(i,j,h,True)*(2*x*y)
        d=C(2*p,h)
        q=x*C(b[i],h)+y*C(b[j],h)
        # Project off W first; add back the parallel component.
        upper=(upper-F*R(q*q,d))*R(1,f)+unit*R((q+z*d)**2,d)
        def hole(v):
            return sum(T(v,a,s)*((-1)**s*C(b[v]-s,b[v]-h)) for s in range(h+1))
        purity=sum(T(a,a,s)*choose(n-2*b[a],h-s) for s in range(h+1))
        lower=T(i,i,h)*(x*x)+T(j,j,h)*(y*y)+T(i,j,h)*(2*x*y)
        lower+=hole(i)*(2*z*x)+hole(j)*(2*z*y)+purity*(z*z)
        cap=R(C(p,h//2)*C(c[a]+h//2,h//2),C(m,h//2))
        if small and h==2:
            cap=R(parameters[4+a],10**6)
        return upper-lower*R(1,cap)

    def gram2(a,x,y):
        i,j=sorted(set(range(3))-{a})
        z=-R(x*c[i]*(c[i]-1)+y*c[j]*(c[j]-1),(m-c[a])*(m-c[a]-1))
        return gram(a,2,x,y,z)

    def gram4(a):
        i,j=sorted(set(range(3))-{a})
        def vec(q):
            return [R(C(m-q+t,t)*C(m-4+t,q-4+t),C(m,q)) if q+t>=4 else R(0)
                    for t in (0,1)]
        A,B,Z=map(vec,(c[i],c[j],m-c[a]))
        def det(v,w):return v[0]*w[1]-v[1]*w[0]
        return gram(a,4,1,det(Z,A)/det(B,Z),det(A,B)/det(B,Z))

    def occ(a):return sum(T(a,i,1) for i in range(3))-unit*b[a]
    yield from map(occ,range(3))
    yield from (transfer(0,2,0)-F,transfer(1,2,0)-F,gap)
    if small:yield unit
    for a,z in [(0,1),(0,2),(1,2)]:
        for s in range(1,b[a],2):yield from (W(a,z,s),Q(a,z,s))
    if not small:yield from map(gram4,range(3))
    def block(indices,h,fn):
        for i in indices:
            for j in indices:
                if j<=i:yield fn(i,j,h)*(1 if i==j else 2)
    yield from block([0,1],1,M)
    if small:
        for h in range(2,9):yield from block(range(3 if h<=6 else 2),h,M)
    else:yield from block([1,2],2,compression)
    for a in range(3):
        x,y=gram2(a,1,0),gram2(a,0,1)
        yield from (x,gram2(a,1,1)-x-y,y)
        if small:
            yield gram4(a)
            if a!=2:
                yield gram(a,6,1,0,0)
                continue
            def test6(i,j):
                return gram(a,6,*[int(v==i)+int(v==j) for v in range(3)])
            diag6=[test6(i,i)*R(1,4) for i in range(3)]
            for i in range(3):
                for j in range(i+1):
                    yield diag6[i] if i==j else test6(i,j)-diag6[i]-diag6[j]
    if not small:
        yield from block([0,1,2],3,M)
        yield from block([1,2],4,compression)
        yield M(1,1,5)
        yield compression(1,1,6)


def check(rows,cs,u):
    def ev(p):
        a=0
        for v in reversed(p):a=a*u+v
        return a
    total=sum(y*ev(p) for y,p in zip(rows,cs,strict=True))
    assert not any(total.values()),list((i,w) for i,w in total.items() if w)[:3]


def positive(cs,sizes,start):
    # Sylvester in each coefficient, via the permutation definition.
    for n in sizes:
        h=n*(n+1)//2
        for col in zip(*cs[start:start+h],strict=True):
            def entry(i,j):
                a,b=max(i,j),min(i,j)
                return col[a*(a+1)//2+b]
            for t in range(1,n+1):
                assert sum((-1)**sum(p[i]>p[j] for j in range(t) for i in range(j))
                           *prod(entry(i,p[i]) for i in range(t)) for p in permutations(range(t)))>0
        start+=h
    assert start==len(cs)



def tail_signs(d):
    # Check leading minors directly on the nonnegative integer ray
    # by Newton interpolation in a different basis.
    count=0
    idx=5
    for n in [1]*30+[2]*5+[3,2,1,1]:
        block=d[idx:idx+n*(n+1)//2]
        idx+=len(block)
        for k in range(1,n+1):
            deg=k*(max(map(len,block))-1)
            def det(x):
                q=[]
                for p in block:
                    w=0
                    for t in p[::-1]:w=w*x+t
                    q.append(w)
                def get(i,j):
                    b,a=sorted((i,j))
                    return q[a*(a+1)//2+b]
                return sum((-1)**sum(p[i]>p[j] for j in range(k) for i in range(j))
                           *prod(get(i,p[i]) for i in range(k)) for p in permutations(range(k)))
            v=[det(x) for x in range(deg+1)]
            assert v[0]>0
            while v:
                assert v[0]>=0
                v=[b-a for a,b in zip(v,v[1:])]
                count+=1
    assert idx==len(d)
    return count

def corrupt(rows,data,x):
    for i,d in enumerate(data):
        trial=data[:]
        trial[i]=d[:-1]+[d[-1]+1]
        try:check(rows,trial,x)
        except AssertionError:continue
        raise AssertionError(i)
    return len(data)



if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    with Path(__file__).with_name('fin45.jsonl').open() as f:
        for m,line in zip(range(28,320),f,strict=True):
            j,params,data=json.loads(line)
            assert j==m
            cs=[[i] for i in data]
            positive(cs,[1]*28+[2]+[3]*5+[2,2]+[2,1,1]*2+[2,1,3],5)
            rows=list(alternate(m,params))
            check(rows,cs,1)
            idx=(m-28)%len(cs)
            cs[idx][0]+=1
            try:check(rows,cs,1)
            except AssertionError:continue
            raise AssertionError((m,idx))
    print('292 finite cases and 292 rejected changes',flush=True)
    d=json.loads(Path(__file__).with_name('tail45.json').read_text())['45']
    for m in range(320,474):
        rows=list(alternate(m))
        check(rows,d,m-320)
    print("154 nodes;",corrupt(rows,d,153),"rejections;",tail_signs(d),"Newton coefficients")
