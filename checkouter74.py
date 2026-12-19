"""Check polynomial, pairing and complementary phase conventions in six orbitals."""
from fractions import Fraction as Q
from math import comb
from itertools import combinations,product

def exact():
    ends=[Q(0),Q(5,14),Q(1,2),Q(1)]
    pivots=[]
    for (c,b,a),l,r in zip([(15,-6,24),(29,-58,60),(29,-43,30)],ends,ends[1:]):
        assert a>0
        pivots.extend(16-(a*x*x+b*x+c) for x in (l,r))
    assert min(pivots)==0 and all(x>0 for x in pivots[:-1])
    w=[Q(comb(34,16-j),comb(37,16)) for j in range(4)]
    assert [111*x for x in w]==[19,16,12,8]
    def gain(n,w,u):
        t=Q(32-w-u,2)
        assert t.denominator==1
        return t*(n+1-u-t)
    assert [gain(34,2*j,0)-285 for j in range(4)]==[19,15,9,1]
    assert [gain(34,2*j+1,1) for j in range(3)]==[285,280,273]
    for j in range(4):assert gain(34,2*j,2)==gain(34,2*j,0)-34
    for j,c in enumerate([16,15,12,2]):
        assert c*w[j]*111==16*(gain(34,2*j,0)-285)
    print('endpoint slacks',*[str(q) for q in pivots])

def phase():
    import numpy as np
    rng=np.random.default_rng(370074)
    pairs=list(combinations(range(6),2))
    fours=list(combinations(range(6),4))
    def vec(n):return rng.normal(size=n)+1j*rng.normal(size=n)
    def complement(C):
        out=[]
        for p in pairs:
            q=tuple(j for j in range(6) if j not in p)
            sign=(-1)**sum(i>j for i in p for j in q)
            out.append(sign*np.conj(C[fours.index(q)]))
        return np.array(out)
    def minors(U,T,bs):
        return np.array([np.linalg.det(U[np.ix_(I,T)]) for I in bs])
    neg=0
    for _ in range(30):
        U=np.linalg.qr(vec(36).reshape(6,6))[0]
        cols=[(2*i,2*i+1) for i in range(3)]
        E=np.array([minors(U,p,pairs) for p in cols])
        F=np.array([minors(U,cols[(i+1)%3]+cols[(i+2)%3],fours) for i in range(3)])
        d=np.linalg.det(U)
        A,D=vec(2)
        B,C=vec(15),vec(15)
        b=E@B.conj()
        c=E@complement(C).conj()
        # Direct minors use the four columns without complementation.
        h=F@C.conj()
        assert np.linalg.norm(h-d*c.conj())<1e-12
        for broken in (d*c,d.conjugate()*c.conj(),-d*c.conj()):
            assert np.linalg.norm(h-broken)>1e-5
            neg+=1
        def val(z):
            return A+b@z+h@(np.roll(z,1)*np.roll(z,-1))+D*d*np.prod(z)
        for eta in (-1,1):
            z=np.exp(-1j*np.angle(b+eta*c))
            z[2]=eta/(d*z[0]*z[1])
            assert abs(abs(z[2])-1)<1e-12
            x=(val(z)-val(z*[-1,-1,1])).real/2
            assert abs(x-sum(abs(b[:2]+eta*c[:2])))<1e-12
    print('phase differences, broken orientations',60,neg)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    exact()
    phase()
