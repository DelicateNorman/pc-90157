"""Small complex controls for the occupation recursion and common phases."""
from fractions import Fraction as Q
from itertools import product
from math import comb
from integer import add,mult,conj,scale,inner,norm,adjoint,indices
from kernelbound32 import counts,cosine
from replaykernelbound32 import spectrum,phase


def pairs():
    # Exact under both complex phases for arbitrary complex coordinates.
    tests=0
    for b in range(2,10):
        z=[(j*j-4,3-2*j) for j in range(b+1)]
        for t in range(1,6):
            values=[]
            for sign in (1,-1):
                u=(Q(4,5),Q(3*sign,5))
                v=(1,0)
                a=(0,0)
                for c in z:
                    a=add(a,mult(c,v))
                    for _ in range(t):v=mult(v,u)
                values.append(mult(a,conj(a))[0])
            assert values[0]!=values[1]
            ans=0
            for j,v in enumerate(z):
                for k,w in enumerate(z):
                    d=t*abs(j-k)
                    q=Q(cosine(d),5**d)
                    assert q==phase(d)
                    ans+=q*mult(v,conj(w))[0]
            assert sum(values)==2*ans
            tests+=1
    return tests


def words(p):
    m=6
    ids=[3<<(2*i) for i in range(m)]
    A=[(1,0),(1,0),(1,0),(1,0),(0,0),(0,0)]
    B=[(0,0),(0,0),(0,1),(0,-1),(0,1),(1,0)]
    modes=[{i:scale(c,Q(1,2)) for i,c in zip(ids,z) if c!=(0,0)} for z in (A,B)]
    assert all(norm(w)==1 for w in modes) and inner(*modes)==(0,0)
    def cost(i,j,D):
        z=(0,0)
        for mask in ids:
            z=add(z,scale(mult(modes[j].get(mask,(0,0)),conj(modes[i].get(mask,(0,0)))),
                          (D&mask).bit_count()))
        return z
    def weight(D):return sum(cost(i,i,D)[0] for i in (0,1))
    X={i:(i%13-5,i%17-9) for i in indices(p)}
    def gram(V):return sum(weight(k)*mult(x,conj(x))[0] for k,x in V.items())
    def split(V):
        lhs=gram(V)
        rhs=0
        for r in range(12):
            c=1<<r
            rhs+=weight(c)*norm(adjoint({c:(1,0)},V))
        assert lhs==rhs
    words=[{():X}]
    for _ in range(p//2+1):
        words.append({I+(i,):adjoint(g,v) for I,v in words[-1].items() for i,g in enumerate(modes)})
    T=[sum(map(norm,z.values())) for z in words]
    E=[sum(map(gram,z.values())) for z in words]
    nonzero=0
    for i in range(1,p//2+1):
        for v in words[i].values():split(v)
        D=0
        for I in words[i-1]:
            for j,k in product((0,1),repeat=2):
                V=words[i][I+(j,)]
                W=words[i][I+(k,)]
                term=inner(V,{t:mult(cost(j,k,t),x) for t,x in W.items()})[0]
                D+=term
                nonzero+=int(j!=k and term!=0)
        assert T[i]**2<=T[i-1]*(T[i]+T[i+1]-D)
        factor=m-((p-2*i-2+1)//2)
        assert factor*(E[i]+i*D)>=2*(i+1)*T[i+1]
    assert nonzero
    return nonzero


def mass():
    from kernelbound32 import bound
    from replaykernelbound32 import estimate
    from pathlib import Path
    import json
    data=json.loads(Path(__file__).with_name('price46.json').read_text())
    # Drop every test using a nonconstant phase. A failure means that
    # the remaining bounds do not pass this sufficient condition.
    rows=[r for r in data if not any(r[4:-1])]
    for f,args in [(bound,(1603,210,rows)),(estimate,(1603,Q(21213,2116),210,rows))]:
        try:f(*args)
        except AssertionError:continue
        raise AssertionError('incomplete phases accepted')
    return 2


def rejection():
    for f in (counts,spectrum):
        try:f(Q(21196,2116),Q(3),Q(145,1000))
        except AssertionError:continue
        raise AssertionError("unsupported cutoff")
    return 2


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print('phase averages, even and odd cross terms, rejected cutoffs and omissions',
          pairs(),words(6),words(5),rejection(),mass())
