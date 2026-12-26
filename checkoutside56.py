"""Four outside orbitals. Additional diagnostics only, separate from both proof calculations."""
from itertools import combinations,permutations
from math import comb,sqrt
from fractions import Fraction as Q
import numpy as np

def check():
    pairs=list(combinations(range(4),2))
    J=np.array([[0 if set(a)&set(b) else (-1)**sum(i>j for i in a for j in b)
                 for b in pairs] for a in pairs])
    # The columns form an orthonormal basis fixed by conjugate complementation.
    E=np.eye(6)
    U=np.column_stack([q for e in E[:3] for q in (e+J@e,1j*(e-J@e))])/sqrt(2)
    assert np.linalg.norm(U.T@J@U-E)<1e-13
    assert np.linalg.norm(U.conj().T@U-E)<1e-13
    rng=np.random.default_rng(9015704)
    n=failed=0
    for rep in range(48):
        # Choose the scaled coefficient rows as a real contraction. Include
        # the extreme case in which all six real directions are saturated.
        T,_=np.linalg.qr(rng.normal(size=(6,6)))
        R,_=np.linalg.qr(rng.normal(size=(6,6)))
        T=T@np.diag(np.ones(6) if rep%3==0 else rng.random(6))@R
        Z=(T[:3]+1j*T[3:])/sqrt(2)
        C=Z@U.T
        B=np.linalg.norm(C,axis=1)**2
        product=C@J@C.T
        assert np.linalg.norm(product-Z@Z.T)<1e-13
        for a,b in combinations(range(3),2):
            assert abs(product[a,b])**2 < (1-B[a])*(1-B[b])+1e-12
            failed+=int(abs((C@J@C.conj().T)[a,b])**2>(1-B[a])*(1-B[b])+1e-6)
        for _ in range(4):
            r=rng.normal(size=6);r/=np.linalg.norm(r)
            W=sqrt(2)*U@r
            A=np.zeros((4,4),complex)
            for (i,j),x in zip(pairs,W):A[i,j]=x;A[j,i]=-x
            assert np.linalg.norm(A@A.conj().T-np.eye(4))<1e-12
            assert np.linalg.norm(C@W.conj())<=1+1.e-12
            n+=1
    assert failed>0
    print('outside frames, conjugation errors detected',n,failed)

def lifting():
    # Work with primitive representatives using one orbital of each of
    # b different pairs and their partners. Count disjoint raised products.
    count=0
    for i,j,k in permutations((8,9,11)):
        F=Q(comb(i+j,i)*comb(28-j,i),comb(28,i))
        for w in (0,2):
            r=i-w//2
            for v in range(5-w):
                u=4-v-w
                for b in range(v%2,min(2*j-v,2*k-u)+1,2):
                    a=j-(v+b)//2
                    t=k-(u+b)//2
                    # A disjoint assignment is a word on three letters.
                    ways={(0,0):1}
                    for h in range(26-b):
                        nxt={}
                        for (s,l),val in ways.items():
                            for S,L in [(s,l),(s+1,l),(s,l+1)]:
                                if S<=r and L<=a and h+1-S-L<=t:
                                    nxt[S,L]=nxt.get((S,L),0)+val
                        ways=nxt
                    sq=Q(ways[r,a]**2,comb(26,r)*comb(26-b,a)*comb(26-b,t))/F
                    assert sq*25<16
                    if w:
                        if b==0:
                            q=j if v else k
                            assert sq*16*comb(28,i)*comb(28,q)<196*comb(26,i-1)*comb(26,q-1)
                        else:assert sq*Q(16,25)<(Q(91,200) if b%2 else Q(7,20))**2
                    count+=1
    print('assignment counts',count)
    assert count==398
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    check()
    lifting()
