"""Extra controls only: paired counts, spectral cutoff and orbital products."""
from fractions import Fraction as F
from full32params import limits
from math import comb as C
def values():
    trial=[(83980,161),(406980,667),(468996,667),(3595636,4495),(8090181,8990)]
    row=[1]
    for m in range(1,33):
        row=[a+b for a,b in zip(row+[0],[0]+row)]
        if m==16:k=row[8]
        if m>=28:
            y=F(k*k*row[16],row[8]*row[8])
            assert y==F(*trial[m-28])
            print('paired',2*m,y)
    assert row[16]==601080390

def bounds():
    count=rejected=0
    for m,(S,w) in limits.items():
        n=C(2*m,2)
        p=F(240,m*(m-1))
        w=F(w,100)
        for y in [F(2),w,F(4),F(6)]:
            for u in [F(2),w,F(4),y]:
                if u>y:continue
                for j in [F(1),F(2),min(u,w)]:
                    # Positive spectra of the correct trace, including repeated top modes.
                    z=min(u,w)
                    rest=(496-y-u-j)/(n-3)
                    assert 0<=rest<j<=z<=u<=y
                    spectrum=[(1,y),(1,u),(1,j),(n-3,rest)]
                    T=sum(k*(a-p)**2 for k,a in spectrum)
                    Q=sum(k*a*(a-p) for k,a in spectrum)
                    assert Q-T==16*p*(m-16)/(m-1)>0 and T<S
                    for b in [z,(u+z)/2,u]:
                        top=(y-b)*(y-p)**2+(u-b)*(u-p)**2+(b-2)*T
                        val=sum(k*(a-p)**2*(a-2) for k,a in spectrum)
                        assert top>=val
                        if top-(u-b)*(u-p)**2<val:rejected+=1
                        count+=1
    assert rejected>0
    print('spectral comparisons and missing-term detections',count,rejected)

def orbital():
    import numpy as np
    from checkorbit86 import keys,check
    gen=np.random.default_rng(61034)
    count=nc=0
    for m,n in [(4,2),(5,3),(6,4),(6,3)]:
        d=2*m;k=2*n
        basis=keys(d,k)
        for i in range(8):
            a=gen.normal(size=len(basis))+1j*gen.normal(size=len(basis))
            for w in ([1,.75],[1,1,1],[1,.75,.5]):
                diff,c=check(a,d,k,[-1-r for r in range(len(w))],np.array(w))
                assert diff>=-1.e-11
                count+=1;nc+=int(c>1.e-6)
    assert nc==count
    print('numerical orbital checks, noncommuting',count,nc)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    values()
    bounds()
    orbital()
