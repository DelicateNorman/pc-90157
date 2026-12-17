"""Reconstruct the four-body flattening of the eight-particle optimizer.
Separate ordering/sign convention from the bit-set calculation in integer.py."""
from collections import Counter
from itertools import combinations, product

D=list(combinations(range(12),4))
def entry(I,J):
    K=list(I+J)
    sign=1
    for j in range(1,8):
        while j and K[j-1]>K[j]:
            K[j-1],K[j]=K[j],K[j-1]
            j-=1
            sign=-sign
    if len(set(K))<8:return 0
    return sign if all(a%2==0 and b==a+1 for a,b in zip(K[::2],K[1::2])) else 0

def doubles(I):
    return sum(2*j in I and 2*j+1 in I for j in range(6))

M={I:{} for I in D}
for I,J in combinations(D,2):
    e=entry(I,J)
    if e:
        assert doubles(I)==doubles(J)
        M[I][J]=M[J][I]=e
assert Counter(len(row) for row in M.values())=={6:15,3:240,1:240}
assert sum(len(row) for row in M.values())==70*15
pairs=[I for I in D if doubles(I)==2]
for I,J in product(pairs,repeat=2):
    assert sum(M[I].get(K,0)*M[J].get(K,0) for K in pairs)>0
assert all(sum(M[I].values())==6 for I in pairs)
print("495 by 495: row counts (degree 6,3,1) = (15,240,240); positive square on top block")
