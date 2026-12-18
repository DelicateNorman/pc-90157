"""Exact checks for descent.md, no third-party dependency. Run with assertions."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb, factorial
from random import Random
from integer import wedge, norm, scale, mult, sgn, plus
from split import lin

def values():
    for k in range(1,13):
        m=3*k-1
        big=Q(comb(2*k,k)**2,comb(3*k,k))
        c=Q(3,4)*big
        # Count ordered complementary groups directly, before normalization.
        ways=factorial(m)//(factorial(k-1)*factorial(k)**2)
        assert c==Q(ways**2,comb(m,k-1)*comb(m,k)**2)
        for i,j in [(k,k),(k,k-1),(k-1,k)]:
            assert c==Q(comb(i+j,i)*comb(m-j,i),comb(m,i))
        # On the whole-pair block the row sum has square c.
        assert c==Q(comb(2*k-1,k)**2,comb(m,k-1))
        if k>=2:
            assert max(comb(k-1+r,k-1) for r in range(k))<comb(2*k-1,k)
            assert m-k-1>=k
            assert Q(3,4)*big-Q(1,10**8)<c
        else:
            assert comb(0,0)==comb(1,0) and m-k-1<k
        print(k,2*m,2*m+1,c,comb(4*k,2*k),comb(4*k-2,2*k))

def sample(k,remove):
    # Independent sparse coefficient sum for a top product.
    N=6*k
    n=N-remove
    full=(1<<N)-1
    rest=(1<<n)-1
    block=full^rest
    rng=Random(100*k+remove)
    def masks(deg):
        return {sum(1<<i for i in rng.sample(range(n),deg))
                for _ in range(20)}
    def draw(indices):
        return {i:(rng.randrange(1,8),rng.randrange(1,5)) for i in sorted(indices)}
    p=2*k
    w=(1<<p)-1
    X=draw(masks(p)|{w,w<<p})
    Y=draw(masks(p-remove)|{rest^(w|(w<<p))})
    V=draw(masks(p)|{w<<p})
    def tri(X,Y,Z):
        S={}
        for i,x in X.items():
            for j,y in Y.items():
                if i&j:continue
                m=rest^(i|j)
                if m in Z:
                    plus(S,0,scale(mult(mult(x,y),Z[m]),sgn(i,j)*sgn(i|j,m)))
        return S.get(0,(0,0))
    q=tri(Y,X,X)
    assert q!=(0,0)
    assert scale(tri(Y,X,V),4)==lin((1,{0:tri(Y,lin((1,X),(1,V)),lin((1,X),(1,V)))}),
                                      (-1,{0:tri(Y,lin((1,X),(-1,V)),lin((1,X),(-1,V)))})).get(0,(0,0))
    for a,b in [(1,1),(2,-1),(-3,2),(0,1),(1,0)]:
        Z=lin((a,X),(b,wedge({block:(1,0)},Y)))
        assert norm(Z)==a*a*norm(X)+b*b*norm(Y)
        val=wedge(Z,wedge(Z,Z)).get(full,(0,0))
        # New orbitals are last. For one new orbital, Y is odd and
        # moving this orbital past it to restore the volume costs a sign.
        goal=scale(q,(-1)**remove*3*a*a*b)
        assert val==goal
        if a*b:
            assert val!=scale(q,(-1)**remove*2*a*a*b)
            assert val!=scale(goal,-1)
    print("complex split, order and multiplicity",k,remove,q)

def rotation(k):
    # Rotate one orbital from the last pair with one from the first pair.
    m=3*k
    i,j,e=1,1<<(2*m-2),1<<(2*m-1)
    u={i:(Q(3,5),0),j:(0,Q(4,5))}
    v={j:(Q(3,5),0),i:(0,Q(4,5))}
    g=lin((1,wedge(u,{2:(1,0)})),(1,{3<<(2*t):(1,0) for t in range(1,m-1)}))
    omega=lin((1,g),(1,wedge({e:(1,0)},v)))
    def divided(g,k):
        a={0:(1,0)}
        for r in range(k):
            a=lin((Q(1,r+1),wedge(a,g)))
        return a
    Z=divided(omega,k)
    X=divided(g,k)
    Y=wedge(v,divided(g,k-1))
    assert Z==lin((1,X),(1,wedge({e:(1,0)},Y)))
    assert norm(X)==2*norm(Y) and norm(Z)==comb(m,k)
    assert norm({t:s for t,s in X.items() if t&j})>0
    from integer import adjoint
    assert not adjoint(v,X)
    assert norm(adjoint(v,Y))==norm(Y)
    F=Q(norm(wedge(X,X)),norm(X)**2)
    assert F==Q(3*comb(2*k,k)**2,4*comb(3*k,k))
    print("rotated partner",k,F)

if __name__=="__main__":
    values()
    for k in (1,2,3,5,12):
        for r in (1,2):sample(k,r)
    for k in (2,3):rotation(k)
