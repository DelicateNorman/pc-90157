"""Integer replay of the overlap quadratic forms for the second batch."""
from math import comb,lcm
from functools import cache
from gmpy2 import mpq

@cache
def terms(K,level):
    assert sum(K)==36 and 0<min(K)<=max(K)<=18 and 1<=level<=15
    active=[i for i,k in enumerate(K) if level<=k]
    # A level above the second largest half-degree has no cross terms.
    diag=[mpq(comb(36-k,level),comb(k,level)) if i in active else mpq(1)
          for i,k in enumerate(K)]
    return active,diag

def matrix(x,row,level,K):
    active,diag=terms(tuple(K),level)
    # Clear denominators in the polarized form. The last three components
    # are imaginary parts, so b*Re(z_i z_j) has opposite diagonal blocks.
    g=[mpq(36-k,18)*t for k,t in zip(K,x)] if level==1 else [0,0,0]
    assert len(g)==3
    diag=[d*row[i] if i in active else mpq(1) for i,d in enumerate(diag)]
    denom=lcm(*(int(t.denominator) for t in diag+g))
    h=[int(t*denom) for t in g]+[0]*3
    q=row[9:15]
    M=[[q[i]*h[j]+q[j]*h[i] for j in range(6)] for i in range(6)]
    for i in range(3):
        d=int(diag[i]*denom)
        M[i][i]+=2*d
        M[i+3][i+3]+=2*d
        j,k=(i+1)%3,(i+2)%3
        if j in active and k in active:
            b,c=denom*row[i+3],denom*row[i+6]
            for s,t,w in [(j,k,b),(j+3,k+3,-b),(j,k+3,c),(j+3,k,c)]:
                M[s][t]+=w
                M[t][s]+=w
    return M

def positive(M):
    # Reverse, fraction-free elimination on the upper triangle.
    p=1
    for k in range(5,-1,-1):
        a=M[k][k]
        assert a>0
        for i in range(k):
            for j in range(i,k):
                M[i][j],rem=divmod(a*M[i][j]-M[i][k]*M[j][k],p)
                assert rem==0
        p=a

def test_form(x,row,level,K):
    assert min(row[:3])>0
    active,_=terms(tuple(K),level)
    if len(active)>=2:positive(matrix(x,row,level,K))
