"""Direct exterior algebra tests with unnormalized Gaussian-integer states."""
from itertools import combinations
from math import comb
import numpy as np

def items(n,k):
    return [sum(1<<i for i in v) for v in combinations(range(n),k)]

def sign(x,y):
    return (-1)**sum((y>>k&1)*(x>>(k+1)).bit_count() for k in range(y.bit_length()))

def star(n,z):
    f=(1<<n)-1
    return {f^x:sign(x,f^x)*c.conjugate() for x,c in z.items()}

def traces(n,z):
    k=next(iter(z)).bit_count()
    out=[]
    for h in range(k+1):
        left=items(n,h)
        right=items(n,k-h)
        A=np.array([[0 if x&y else sign(x,y)*z[x+y] for y in right] for x in left],complex)
        # Small integer products and sums, all intermediate integers below 2^53.
        if A.shape[0]>A.shape[1]:A=A.T
        B=A@A.conj().T
        value=np.sum(B.real**2+B.imag**2)
        assert 0<=value<2**53 and value==int(value)
        out.append(int(value))
    return out

rng=np.random.default_rng(819530)
count=altered=0
for n in [6,8,10]:
    for k in range(1,n//2+1):
        for j in range(5):
            z={x:complex(*rng.integers(-2,3,2)) for x in items(n,k)}
            w=star(n,z)
            t=traces(n,z);u=traces(n,w)
            assert t==t[::-1] and u==u[::-1]
            for r,v in enumerate(u):
                assert v==sum(c*comb(n-2*k,r-i) for i,c in enumerate(t[:r+1]))
                count+=1
            if n!=2*k:
                assert u[1]!=t[1]-(n-2*k)*t[0]
                altered+=1
print(count,'complementary trace identities,',altered,'wrong signs rejected')
